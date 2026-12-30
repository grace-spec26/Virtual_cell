"""Read-only Phase 3C audit of an unpacked 4DWCM run."""
import argparse
import csv
from dataclasses import dataclass, field
import json
from pathlib import Path
import re

import h5py
import numpy as np

from . import chromosome, conditions, replay, study

ROOT = conditions.ROOT
PLAN = ROOT / "config/phase3c_conditions.csv"
TARGET = 900
INVALID = (OSError, ValueError, IndexError, KeyError, TypeError, csv.Error, OverflowError)


def table(path):
    with path.open(encoding='utf-8-sig', newline='') as src:
        return list(csv.DictReader(src, strict=True))


def check_inputs():
    """Check the committed model inputs and resolve the separate exploratory CSV."""
    config = json.loads((ROOT / 'config/fix02.json').read_text())
    for name, digest in config['input_sha256'].items():
        if study.digest(ROOT / 'input_data' / name) != digest:
            raise ValueError(f'model input mismatch: {name}')
    entries = conditions.catalog(ROOT)
    base = conditions.reference_medium(entries)
    maps = conditions.resolve_conditions(PLAN, base, entries)
    diff = {label: {k: v for k, v in medium.items() if v != base[k]}
            for label, medium in maps.items()}
    if len(base) != 52 or base['M_glc__D_e'] != 42.78 or diff != {
            'reference': {}, 'glucose_half': {'M_glc__D_e': 21.39}}:
        raise ValueError('unexpected Phase 3C medium difference')
    return diff


def read_log(path):
    t = 0
    area = volume = grid = None
    pending = None
    replication = None
    loads, geometry, completed = [], [], []
    fail = re.compile(r'rescue|traceback|segmentation fault|fatal error|error:|caught signal', re.I)
    with path.open(errors='replace') as src:
        for line in src:
            if line.startswith('Current biological time:'):
                t = round(float(line.split()[-1]), 6)
            elif line.startswith('SA:'):
                area = float(line.split()[-1])*1e18
            elif line.startswith('V:'):
                volume = float(line.split()[-1])*1e27
            elif line.startswith('cyto radius:'):
                grid = int(line.split()[-1])
            elif line.startswith('cyto radius nm:'):
                if None in (area, volume, grid):
                    raise ValueError(f'incomplete architecture log at {t:g} s')
                geometry.append((t, area, volume, float(line.split()[-1])*1e9, grid))
                area = volume = grid = None
            elif '/dna_monomers_' in line and line.strip().endswith('.bin'):
                pending = Path(line.strip()).name
            elif line.startswith('Chromosome configuration ready to load'):
                step = round((t - chromosome.UPDATE_S) * chromosome.STEPS_PER_SECOND)
                if pending != f'dna_monomers_{step or chromosome.FIRST_STEP}.bin':
                    raise ValueError(f'wrong chromosome file at {t:g} s: {pending}')
                pending = None
                loads.append(t)
            elif line.startswith('Chromosome Update Complete'):
                completed.append(t)
            elif line.startswith('REPLICATION STARTED') and replication is None:
                replication = t
            elif fail.search(line):
                raise ValueError(f'{t:g} s: {line.strip()[:150]}')
    if not geometry or [g[0] for g in geometry[1:]] != completed:
        raise ValueError('missing chromosome/geometry completion')
    return geometry, loads, replication, t


def read_masks(path):
    """Stream one site frame at a time. Store only changed central sections."""
    with h5py.File(path, 'r') as h:
        names = h['Parameters'].attrs['siteTypeNames']
        if isinstance(names, bytes):
            names = names.decode()
        code = names.split(',').index('membrane')
        group = h['Simulations/0000001']
        times = group['SiteTimes'][:].ravel().tolist()
        initial = h['Model/Diffusion/LatticeSites'][:].T == code
        masks = {}
        previous = None
        for t, name in zip(times, sorted(group['Sites']), strict=True):
            mask = group['Sites'][name][:].T == code
            if mask.shape != initial.shape or not mask.any() or (t == 0 and not np.array_equal(initial, mask)):
                raise ValueError(f'invalid membrane at {t:g} s')
            if not np.array_equal(previous, mask):
                masks[t] = mask[mask.shape[0]//2].copy()
            previous = mask
        return times, masks


def expansion(times, masks, grid, duration):
    if list(times) != list(range(duration+1)) or 0 not in masks or not grid or grid[0][0] != 0:
        raise ValueError('incomplete membrane or architecture observations')
    increases = [b[0] for a, b in zip(grid, grid[1:]) if b[1] > a[1]]
    changed = [t for t in masks if t > 0]
    if increases and increases != changed:
        raise ValueError('grid increase lacks a coincident membrane change')
    if changed and not increases:
        raise ValueError('membrane change without grid increase')
    if not increases:
        return duration, None
    return increases[0]-1, increases[0]


@dataclass
class Audit:
    run_id: str
    condition: str = 'unknown'
    duration: int = 0
    source: str = 'raw'
    errors: list = field(default_factory=list)
    flags: list = field(default_factory=list)
    frames: list = field(default_factory=list)
    masks: dict = field(default_factory=dict)
    steps: list = field(default_factory=list)
    metrics: dict = field(default_factory=lambda: dict(
        growth_900_pct=None, expansion_status='unknown', expansion_s=None))
    manifest: dict = field(default_factory=dict)
    bindings: dict = field(default_factory=dict)

    @property
    def eligible(self):
        return (not self.errors and self.condition in ('reference', 'glucose_half')
                and self.source == 'raw' and self.duration == TARGET
                and bool(self.manifest) and self.metrics['growth_900_pct'] is not None)

    def report(self):
        return dict(run_id=self.run_id, condition=self.condition, duration_s=self.duration,
                    evidence=self.source, eligible=self.eligible, errors=self.errors,
                    flags=self.flags, **self.metrics)


def _verify_study(run, data, config):
    m = run.manifest
    label = run.condition
    if m['simulation_status'] != 'returned' or m['binding_status'] != 'verified' or m['binding_errors']:
        raise ValueError('incomplete simulation or unverified bindings')
    if m['solver'] != dict(config['solver'], topology='passed'):
        raise ValueError('corrected solver identity/topology mismatch')
    if any(m['input_sha256'][k] != v for k, v in config['input_sha256'].items()):
        raise ValueError('original input hash mismatch')
    for name in ('conditions.csv', 'runs.csv'):
        if study.digest(data/name) != m['input_sha256'][name]:
            raise ValueError(f'changed {name}')
    entries = conditions.catalog(ROOT)
    base = conditions.reference_medium(entries)
    maps = conditions.resolve_conditions(data/'conditions.csv', base, entries)
    expected = maps[label]
    rows = [r for r in study.validate_runs(data/'runs.csv', maps) if r['run_id'] == run.run_id]
    if (len(rows) != 1 or any(m[k] != v for k, v in rows[0].items())
            or m['duration_s'] != run.duration or m['membrane'] != 1 or m['gpu_index'] != 0
            or not m['initial_counts_sha256'] or not m['code_sha256']
            or m['wcm_revision'] in ('', 'unknown')):
        raise ValueError('run settings or provenance mismatch')
    changes = {k: v for k, v in expected.items() if base[k] != v}
    allowed = dict(check_inputs(), identity_check={})
    if changes != allowed[label] or changes != m['overrides_mM']:
        raise ValueError('unexpected medium override')
    loaded = table(data/'resolved_medium.csv')
    if (len(loaded) != len(expected) or any(r['condition_id'] != label for r in loaded)
            or {'M_'+r['met_id']: float(r['conc_mM']) for r in loaded} != expected
            or study._checksum(expected) != m['medium_sha256']):
        raise ValueError('resolved concentrations disagree with study')
    targets = {(k, name) for k, entry in entries.items() for name in entry.reactions}
    rows = table(data/'bindings.csv')
    if {(r['met_id'], r['reaction']) for r in rows} != targets or len(rows) != len(targets):
        raise ValueError('missing, extra or duplicate reaction mapping')
    for r in rows:
        key = (r['met_id'], r['reaction'], r['parameter'])
        value = float(r['conc_mM'])
        if not key[-1] or r['verified'] != 'True' or value != expected['M_'+key[0]]:
            raise ValueError(f'invalid ODE readback: {key}')
        run.bindings[key] = value
    if run.bindings.get(('glc__D_e', 'GLCpts4', 'Sub1')) != expected['M_glc__D_e']:
        raise ValueError('missing glucose binding')
    run.metrics.update(bindings=len(rows), binding_ids=len({r['met_id'] for r in rows}),
                       glucose_mM=expected['M_glc__D_e'], **config['solver'],
                       dna_seed=m['dna_seed'], replicate=m['replicate'],
                       initial_counts_sha256=m['initial_counts_sha256'], revision=m['wcm_revision'])


def _verify_legacy(run, meta, config):
    def hashes(name):
        pairs = (line.split(None, 1) for line in (meta/name).read_text().splitlines())
        return {Path(file).name: digest for digest, file in pairs}
    inputs, runtime = hashes('inputs.sha256'), hashes('runtime.sha256')
    run.metrics.update(btree_sha256=runtime.get('btree_chromo'),
                       lammps_sha256=runtime.get('liblammps.so.0'))
    if any(inputs.get(k) != v for k, v in config['input_sha256'].items()):
        run.errors.append('legacy input hash mismatch')
    if (runtime.get('btree_chromo') != config['solver']['btree_sha256']
            or runtime.get('liblammps.so.0') != config['solver']['lammps_sha256']):
        run.errors.append('legacy solver differs from fix02')


def _geometry(run, geometry, times, duration):
    expected = [0, .0125, *range(4, duration+1, 4)]
    if [g[0] for g in geometry] != expected:
        raise ValueError('missing or mistimed architecture observations')
    by_time = {f.time_s: f for f in run.frames}
    for t, area, vol, radius, grid in geometry:
        frame = by_time.get(t, by_time[int(t)])
        if (not np.isfinite([area, vol, radius]).all() or min(area, vol, radius, grid) <= 0
                or int(radius / 10) != grid
                or abs(area-frame.area_nm2) > .001 or abs(vol-frame.volume_nm3) >= 1000
                or (not frame.division_started and abs(radius-frame.radius_nm) > .001)):
            raise ValueError(f'geometry disagrees with counts at {t:g} s')
    first_lobe = next((f.time_s for f in run.frames if f.division_started), None)
    run.metrics.update(architecture_frames=len(geometry), membrane_frames=len(times),
                       estimated_constriction_s=first_lobe)
    end = duration if first_lobe is None else int(first_lobe)-1
    if list(times) != list(range(duration+1)):
        raise ValueError('missing membrane frame')
    last, event = expansion(times[:end+1], {t: m for t, m in run.masks.items() if t <= end},
                            [(g[0], g[-1]) for g in geometry if g[0] <= end], end)
    run.metrics.update(expansion_status='observed' if event is not None else 'censored',
                       last_unchanged_s=last, expansion_s=event)


def _numerical(run):
    rows = run.steps
    def times(key):
        return [r['load_s'] if r['load_s'] is not None else r['launch_s'] for r in rows if r[key]]
    over = times('over_limit')
    bad = [r['load_s'] for r in rows if r['angle_ok'] is False]
    run.metrics.update(raw_jobs=sum(s.get('evidence') != 'saved' for s in rows),
                       jobs=len(rows), loaded=sum(s['load_s'] is not None for s in rows),
                       printed_fene=sum(s['printed'] for s in rows),
                       warning_updates=len(times('printed')), suppressed_updates=len(times('suppressed')),
                       max_saved_A=max((s['max_A'] for s in rows), default=None),
                       bonds_measured=sum(s['bonds'] for s in rows),
                       over_limit_s=over, above_warning_s=times('above_warning'), bad_angle_s=bad)
    if times('printed'):
        run.flags.append('FENE overstretch warnings')
    if times('suppressed'):
        run.flags.append('warning suppression, printed counts are lower bounds')
    if over:
        run.errors.append('saved FENE bond at or above 51 Å')
    elif times('above_warning'):
        run.errors.append('saved bond in warning range requires review')
    if bad:
        run.errors.append('missing or repeated replication fork angle')


def _archive_masks(meta):
    with np.load(meta/'grids.npz', allow_pickle=False) as z:
        history = z['history']
        changes = z['change_times']
        masks = {t: m for t, m in zip(changes.tolist(), z['masks'], strict=True)}
        if not np.array_equal(masks[0], z['initial']) or not np.array_equal(masks[changes[-1]], z['at_target']):
            raise ValueError('archived membrane endpoints disagree')
        for t, sites, *_ in history:
            if masks[changes[np.searchsorted(changes, t, side='right')-1]].sum() != sites:
                raise ValueError('archived site counts disagree')
        return history[:, 0].tolist(), {t: m[len(m)//2] for t, m in masks.items()}


def _saved_steps(meta, folder, loads):
    """Historical measurements only. Neither format qualifies a study replicate."""
    rows = []
    if (meta/'endpoint_audit.csv').exists():
        for r in table(meta/'endpoint_audit.csv'):
            if r['finished'] != 'True' or r['repeated'] != 'False':
                raise ValueError('unfinished or repeated archived job')
            rows.append(dict(load_s=int(r['load_s']), launch_s=float(r['launch_s']),
                             printed=int(r['printed_FENE']), suppressed=r['suppressed']=='True',
                             max_A=float(r['max_A']), bonds=int(r['bonds']),
                             above_warning=int(r['above_warning']), over_limit=int(r['at_or_over_limit']),
                             angle_ok=r['restored_angles']=='1' if r['tip'] else None))
    else:
        for r in table(folder/'bond_lengths.csv'):
            rows.append(dict(load_s=float(r['load_s']), launch_s=float(r['launch_s']),
                             printed=int(r['min_printed'])+int(r['run_printed']),
                             suppressed=bool(int(r['suppressed'])), max_A=float(r['end_max_A']),
                             bonds=int(r['bonds']), above_warning=int(r['end_above_warning']),
                             over_limit=int(r['end_at_or_above_R0']), angle_ok=None))
    if [r['load_s'] for r in rows] != loads or not rows:
        raise ValueError('saved endpoints do not match chromosome loads')
    for r in rows:
        if (not np.isfinite(r['max_A']) or r['max_A'] <= 0 or r['bonds'] <= 0
                or bool(r['over_limit']) != (r['max_A'] >= chromosome.LIMIT_A)
                or bool(r['above_warning']) != (r['max_A'] > chromosome.WARNING_A)):
            raise ValueError('inconsistent saved bond measurements')
    return rows


def _archive_checksums(meta, data):
    for line in (meta/'summary.sha256').read_text().splitlines():
        digest, name = line.split(None, 1)
        file = Path(name).name
        if file in ('geometry.csv', 'grids.npz', 'inputs.sha256', 'runtime.sha256',
                    'exit', 'run.log', 'sim_args.txt'):
            if study.digest((data if file == 'sim_args.txt' else meta)/file) != digest:
                raise ValueError(f'archive checksum mismatch: {file}')


def audit_run(run_dir: Path, *, archived=False) -> Audit:
    """Accept a single run archive, its raw/ directory, or its project/Data/<id>."""
    path = Path(run_dir).resolve()
    if path.parent.name == 'Data':
        data, root = path, path.parents[2]
    else:
        root = path/'raw' if (path/'raw').is_dir() else path
        candidates = [p for p in (root/'project/Data').glob('*') if p.is_dir()]
        if len(candidates) != 1:
            raise ValueError(f'{path}: expected one run under project/Data')
        data = candidates[0]
    run = Audit(data.name)
    meta = root/'runs'/data.name
    legacy = meta.is_dir() and not (data/'manifest.json').exists()
    saved = archived and legacy
    if legacy:
        run.condition = 'historical'
        run.source = 'legacy cross-check' if saved else 'legacy raw'
    else:
        meta = root
    try:
        if (meta/'exit').read_text().strip() != '0':
            run.errors.append('nonzero simulator exit')
    except OSError as exc:
        run.errors.append(f'missing simulator exit: {exc}')
    try:
        args = dict(line.strip().split(' : ', 1) for line in (data/'sim_args.txt').read_text().splitlines()
                    if ' : ' in line)
        run.duration = int(args['simTime'])
        if run.duration <= 0 or args['outputDir'] != data.name or args['membrane'] != '1':
            raise ValueError('invalid simulation settings')
        config = json.loads((ROOT/'config/fix02.json').read_text())
        if legacy:
            _verify_legacy(run, meta, config)
            if saved:
                _archive_checksums(meta, data)
        else:
            run.manifest = json.loads((data/'manifest.json').read_text())
            run.condition = run.manifest['condition_id']
            _verify_study(run, data, config)
            if (int(args['dnaRngSeed']) != run.manifest['dna_seed'] or args['cudaDevices'] != '0'
                    or args['condition_id'] != run.condition):
                raise ValueError('simulator arguments disagree with manifest')
    except INVALID as exc:
        run.errors.append(f'provenance or completion: {exc}')
    if run.duration <= 0:
        return run
    geometry, loads = [], []
    try:
        geometry, loads, replication, last = read_log(meta/'run.log')
        run.metrics.update(replication_s=replication, last_hook_s=last)
        if last != run.duration or loads != list(range(4, run.duration+1, 4)):
            raise ValueError('incomplete hooks or chromosome loads')
    except INVALID as exc:
        run.errors.append(f'run log: {exc}')
    try:
        counts = data/'counts_and_fluxes.csv'
        run.metrics['counts_source'] = 'counts_and_fluxes.csv'
        if saved and not chromosome.local_file(counts):
            run.metrics['counts_source'] = 'archived geometry'
            run.frames = replay.read_frames(root.parent/'trajectory.csv')
            if [f.time_s for f in run.frames] != [g[0] for g in geometry]:
                raise ValueError('archive trajectory timestamps disagree')
        else:
            run.frames = replay.read_frames(data/'counts_and_fluxes.csv')
            if [f.time_s for f in run.frames] != list(range(run.duration+1)):
                raise ValueError('incomplete count trajectory')
        first, last = run.frames[0], run.frames[-1]
        run.metrics.update(start_area_nm2=first.area_nm2, end_area_nm2=last.area_nm2,
                           last_sample_s=last.time_s, frame_count=len(run.frames))
        if first.time_s == 0 and last.time_s == TARGET and run.duration == TARGET:
            run.metrics['growth_900_pct'] = 100*(last.area_nm2/first.area_nm2-1)
        use_snapshots = saved and not chromosome.local_file(data/'MinCell.lm')
        run.metrics['grid_source'] = 'grids.npz' if use_snapshots else 'MinCell.lm'
        times, run.masks = _archive_masks(meta) if use_snapshots else read_masks(data/'MinCell.lm')
        if saved and not use_snapshots:
            stamps, snapshots = _archive_masks(meta)
            if times != stamps or snapshots.keys() != run.masks.keys() or any(
                    not np.array_equal(run.masks[t], snapshots[t]) for t in snapshots):
                raise ValueError('raw and saved membrane sections disagree')
        _geometry(run, geometry, times, run.duration)
    except INVALID as exc:
        run.errors.append(f'geometry: {exc}')
    try:
        if saved:
            run.steps = _saved_steps(meta, root.parent, loads)
            chromosome.cross_check(data/'DNA', run.steps)
        else:
            run.steps, errors = chromosome.inspect_steps(data/'DNA', run.duration, loads)
            run.errors.extend(errors)
        _numerical(run)
    except INVALID as exc:
        run.errors.append(f'chromosome: {exc}')
    return run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path, nargs='?')
    parser.add_argument('--saved-legacy', action='store_true', help='use historical endpoint tables and grid snapshots')
    args = parser.parse_args()
    if args.archive is None:
        print(json.dumps(check_inputs(), indent=2))
        return
    result = audit_run(args.archive, archived=args.saved_legacy)
    print(json.dumps(result.report(), indent=2, allow_nan=False))
    if result.errors:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
