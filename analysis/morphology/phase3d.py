"""Local Phase 3D design checks and exploratory energy profiles from audited cells."""
import argparse
import csv
from io import TextIOWrapper
import json
from pathlib import Path
import re
import tarfile

import numpy as np
import pandas as pd

from . import audit, conditions, study

PLAN = conditions.ROOT / 'config/phase3d_draft.csv'
NUCLEOTIDES = ('atp', 'adp', 'amp')
WINDOW = 20


def read_series(stream, duration):
    """Read selected rows of the transposed counts table, retaining original counts."""
    keys = {'Time', 'Volume', 'SA_total', 'F_GLCpts4', 'M_atp_c', 'M_adp_c', 'M_amp_c'}
    rows = {}
    for row in csv.reader(stream, strict=True):
        if not row or row[0] not in keys:
            continue
        key = row[0]
        if key in rows:
            raise ValueError(f'duplicate {key}')
        values = np.asarray(row[1:], dtype=float)
        if len(values) != duration + 1 or not np.isfinite(values).all():
            raise ValueError(f'incomplete or nonfinite {key}')
        rows[key] = values
    if keys - rows.keys():
        raise ValueError(f'missing rows {sorted(keys - rows.keys())}')
    if not np.array_equal(rows['Time'], np.arange(duration + 1)):
        raise ValueError('expected consecutive seconds from 0 through duration')
    if (rows['Volume'] <= 0).any() or (rows['SA_total'] <= 0).any():
        raise ValueError('expected positive volume and area')

    # Communicate.updateSA saves truncated volume in 10^-21 L. Use the model's NA.
    volume = rows['Volume'] * 1e-21
    data = pd.DataFrame(dict(time_s=rows['Time'].astype(int), volume_aL=volume * 1e18,
                             area_nm2=rows['SA_total'], glucose_flux=rows['F_GLCpts4']))
    for name in NUCLEOTIDES:
        count = rows[f'M_{name}_c']
        if (count < 0).any() or (count != np.floor(count)).any():
            raise ValueError(f'invalid {name} molecule counts')
        data[name + '_count'] = count
        data[name + '_mM'] = 1000 * count / (6.022e23 * volume)
    total = data.atp_count + data.adp_count + data.amp_count
    if (total == 0).any():
        raise ValueError('undefined energy charge for an empty adenylate pool')
    data['energy_charge'] = (data.atp_count + 0.5 * data.adp_count) / total
    data['area_gain_pct'] = 100 * (data.area_nm2 / data.area_nm2.iloc[0] - 1)
    return data


def event_summary(data, expansion, width=WINDOW):
    """Use complete windows strictly before and after the first observed expansion."""
    result = dict(atp_before_mM=None, atp_at_expansion_mM=None, atp_after_mM=None)
    if expansion is None:
        return result
    if expansion != int(expansion) or not 0 < expansion < len(data):
        raise ValueError('expansion outside the observed trajectory')
    t = int(expansion)
    result['atp_at_expansion_mM'] = data.atp_mM.iloc[t]
    if t >= width:
        result['atp_before_mM'] = data.atp_mM.iloc[t-width:t].median()
    if t + width < len(data):
        result['atp_after_mM'] = data.atp_mM.iloc[t+1:t+width+1].median()
    return result


def read_archive(folder, quality, expected):
    """Read only regular members of a verified archive. Never unpack or load pickles."""
    name = quality['run_id']
    if not re.fullmatch(r'[A-Za-z0-9_]+', name):
        raise ValueError('invalid run ID')
    path = folder / (name + '.tgz')
    if study.digest(path) != expected:
        raise ValueError(f'{name} failed SHA-256 verification')
    prefix = f'project/Data/{name}/'
    readers = {prefix + 'manifest.json': json.load,
               prefix + 'bindings.csv': lambda f: list(csv.DictReader(f, strict=True)),
               prefix + 'counts_and_fluxes.csv': lambda f: read_series(f, quality['duration_s'])}
    values = {}
    with tarfile.open(path, 'r:gz') as archive:
        for member in archive:
            if member.name not in readers:
                continue
            if not member.isfile() or member.name in values:
                raise ValueError(f'invalid or duplicate {member.name}')
            with TextIOWrapper(archive.extractfile(member), encoding='utf-8-sig') as stream:
                values[member.name] = readers[member.name](stream)
    if readers.keys() != values.keys():
        raise ValueError(f'missing archived data for {name}')
    return (values[prefix + 'manifest.json'], values[prefix + 'counts_and_fluxes.csv'],
            values[prefix + 'bindings.csv'])


def binding_plan(entries, maps, rows, source='reference'):
    """Link proposed changes to parameter names observed in an existing pilot."""
    targets = {(key, r) for key, entry in entries.items() for r in entry.reactions}
    observed = {(r['met_id'], r['reaction']): r for r in rows}
    if observed.keys() != targets or len(rows) != len(targets):
        raise ValueError('missing, extra or duplicate pilot bindings')
    changes = []
    for key, reaction in sorted(targets):
        row = observed[key, reaction]
        metabolite = 'M_' + key
        if (row['verified'] != 'True' or not row['parameter'].strip()
                or float(row['conc_mM']) != maps[source][metabolite]):
            raise ValueError(f'invalid pilot binding for {key} / {reaction}')
        for label, medium in maps.items():
            value = medium[metabolite]
            if value != maps['reference'][metabolite]:
                changes.append(dict(condition_id=label, met_id=key, reaction=reaction,
                                    parameter=row['parameter'], expected_mM=value))
    return pd.DataFrame(changes).sort_values(['condition_id', 'met_id', 'reaction'])


def check_quality(q):
    if (not q['eligible'] or q['errors'] or q['evidence'] != 'raw'
            or q['duration_s'] != 900 or q['loaded'] != 225
            or q['grid_source'] != 'MinCell.lm' or q['membrane_frames'] != 901):
        raise ValueError('expected an eligible, fully audited 900 s pilot')
    event = q['expansion_s']
    if q['expansion_status'] == 'observed' and event is not None:
        if q['last_unchanged_s'] == event - 1 and 0 < event <= 900:
            return
    if q['expansion_status'] == 'censored' and event is None and q['last_unchanged_s'] == 900:
        return
    raise ValueError('inconsistent membrane expansion evidence')


def check_identity(q, manifest, data, maps, inputs):
    """Bind prior quality decisions to the very same run and baseline inputs."""
    label = q['condition']
    if (manifest['run_id'] != q['run_id'] or manifest['condition_id'] != label
            or manifest['duration_s'] != q['duration_s']
            or manifest['initial_counts_sha256'] != q['initial_counts_sha256']
            or manifest['dna_seed'] != q['dna_seed']
            or manifest['wcm_revision'] != q['revision']
            or manifest['medium_sha256'] != study._checksum(maps[label])
            or manifest['simulation_status'] != 'returned'
            or manifest['binding_status'] != 'verified' or manifest['binding_errors']
            or manifest['solver'] != dict(topology='passed', btree_sha256=q['btree_sha256'],
                                           lammps_sha256=q['lammps_sha256'])
            or any(manifest['input_sha256'][k] != v for k, v in inputs.items())
            or data.area_nm2.iloc[0] != q['start_area_nm2']
            or data.area_nm2.iloc[-1] != q['end_area_nm2']):
        raise ValueError(f"pilot and audit disagree for {q['run_id']}")


def pilot_profiles(folder, entries, maps):
    quality = json.loads((folder / 'comparison/quality.json').read_text())
    if len(quality) != 2 or {q['condition'] for q in quality} != {'reference', 'glucose_half'}:
        raise ValueError('expected the audited reference and half-glucose pilot pair')
    hashes = {}
    for line in (folder / 'SHA256SUMS').read_text().splitlines():
        digest, filename = line.split()
        if filename in hashes:
            raise ValueError(f'duplicate digest for {filename}')
        hashes[filename] = digest
    inputs = json.loads((conditions.ROOT / 'config/fix02.json').read_text())['input_sha256']
    summaries, profiles = [], []
    for q in sorted(quality, key=lambda item: item['condition'], reverse=True):
        check_quality(q)
        name, label = q['run_id'], q['condition']
        digest = hashes[name + '.tgz']
        manifest, data, bindings = read_archive(folder, q, digest)
        check_identity(q, manifest, data, maps, inputs)
        plan = binding_plan(entries, maps, bindings, label)
        identity = (manifest['solver'], manifest['code_sha256'], manifest['wcm_revision'])
        if not profiles:
            first_identity = identity
            first_plan = plan
        elif (identity != first_identity or not first_plan.equals(plan)
              or q['dna_seed'] == summaries[0]['dna_seed']):
            raise ValueError('pilot requires matched software, binding targets and distinct DNA seeds')
        data['run_id'], data['condition'] = name, label
        data['seconds_from_expansion'] = (data.time_s - q['expansion_s']
                                          if q['expansion_s'] is not None else np.nan)
        profiles.append(data)
        summaries.append(dict(
            run_id=name, condition=label, dna_seed=q['dna_seed'], flags=' | '.join(q['flags']),
            warning_updates=q['warning_updates'], expansion_s=q['expansion_s'],
            area_gain_pct=data.area_gain_pct.iloc[-1], median_atp_mM=data.atp_mM.median(),
            median_energy_charge=data.energy_charge.median(),
            **event_summary(data, q['expansion_s']), archive_sha256=digest))
    return pd.DataFrame(summaries), pd.concat(profiles, ignore_index=True), first_plan


def plot_profiles(output, summaries, data):
    from matplotlib.figure import Figure

    fig = Figure(figsize=(11, 8), facecolor='#fafbfc')
    axes = fig.subplots(3, 1, sharex=True)
    fig.subplots_adjust(left=.1, right=.96, top=.84, bottom=.145, hspace=.18)
    fig.text(.1, .945, 'Syn3A membrane growth and intracellular ATP', fontsize=20,
             weight='bold', color='#172f43')
    fig.text(.1, .905, 'Phase 3C.4 pilot   /   one cell per condition   /   dotted lines mark first grid expansion',
             color='#516774', fontsize=11)
    for row, color in zip(summaries.itertuples(), ('#006b68', '#b34818')):
        cell = data[data.run_id == row.run_id]
        label = 'Reference' if row.condition == 'reference' else 'Half glucose'
        marker = f'{row.expansion_s:g} s' if pd.notna(row.expansion_s) else 'no expansion'
        axes[0].plot(cell.time_s, cell.area_gain_pct, color=color, lw=2.2,
                     label=f'{label}  ·  {row.run_id}  ·  {marker}')
        for ax, field in zip(axes[1:], ['atp_mM', 'energy_charge']):
            values = cell[field]
            ax.plot(cell.time_s, values, color=color, lw=.7, alpha=.3)
            ax.plot(cell.time_s, values.rolling(21, center=True).median(), color=color, lw=1.7)
        if pd.notna(row.expansion_s):
            for ax in axes:
                ax.axvline(row.expansion_s, color=color, ls=':', lw=1.45)
    for ax, label in zip(axes, ['Area gain (%)', 'ATP (mM)', 'Energy charge']):
        ax.set_ylabel(label, color='#172f43')
        ax.set_xlim(0, 900)
        ax.set_xticks(np.arange(0, 901, 100))
        ax.tick_params(colors='#516774', length=0, pad=6)
        ax.spines[:].set_visible(False)
        ax.grid(axis='y', color='#e2e8ed')
    axes[0].legend(loc='lower left', bbox_to_anchor=(0, 1), ncol=2, frameon=False,
                   borderaxespad=0)
    axes[-1].set_xlabel('Simulated time (s)', color='#172f43')
    fig.text(.1, .044, 'ATP and charge show one-second samples and centered 21-s medians. '
             'See cells.csv for numerical warnings.', color='#516774', fontsize=10)
    fig.savefig(output / 'energy.png', dpi=150)


def prepare(output, pilot=None):
    if output.exists():
        raise FileExistsError(f'choose a new report directory instead of {output}')
    audit.check_inputs()
    entries = conditions.catalog(conditions.ROOT)
    maps = conditions.resolve_conditions(PLAN, conditions.reference_medium(entries), entries)
    if pilot is not None:
        summaries, profiles, plan = pilot_profiles(pilot, entries, maps)
    conditions.export_reports(output, entries, maps)
    if pilot is not None:
        plan.to_csv(output / 'expected_bindings.csv', index=False)
        summaries.to_csv(output / 'cells.csv', index=False)
        profiles.to_csv(output / 'energy.csv', index=False)
        plot_profiles(output, summaries, profiles)
    print(f'Validated {len(maps)} draft media including reference. Reports in {output}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pilot', type=Path, help='optional Phase 3C.4 backup with comparison/quality.json')
    parser.add_argument('-o', '--output', type=Path, required=True, help='new local output directory')
    args = parser.parse_args()
    try:
        prepare(args.output, args.pilot)
    except (OSError, KeyError, ValueError, tarfile.TarError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
