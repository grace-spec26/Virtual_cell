"""Read-only checks for 4DWCM chromosome jobs and their saved FENE endpoints."""
from hashlib import sha256
from pathlib import Path
import re

import numpy as np

LIMIT_A = 51.0
WARNING_A = LIMIT_A * np.sqrt(.9)
FIRST_STEP = 250
STEPS_PER_SECOND = 20000
UPDATE_S = 4


def _section(header, name, data, width):
    count = re.search(rb"(?m)^\s*(\d+)\s+" + name + rb"\s*$", header)
    if not count:
        raise ValueError(f"missing {name.decode()} count")
    values = np.fromstring(data.split(b'\n', 1)[1].decode(), sep=" ", dtype=np.int64)
    if values.size != int(count[1]) * width:
        raise ValueError(f"incomplete {name.decode()} table")
    return values.reshape(-1, width)


def read_step(dna: Path, step: int) -> dict:
    """Measure the actual saved coordinates along type-1 edges, in angstroms."""
    log = (dna / f'log_{step}.log').read_text(errors='replace')
    if 'Total wall time:' not in log or re.search(r'(?im)^ERROR|Bad FENE bond|lost atoms|segmentation fault', log):
        raise ValueError('unfinished or failed chromosome job')
    if 'bond_coeff 1 fene/kk 0.0532899653979239 51 0.616032 34' not in log:
        raise ValueError('unrecognized FENE coefficients')
    raw = (dna / f'dna_monomers_{step}.bin').read_bytes()
    xyz = np.frombuffer(raw, dtype='<f8').reshape(-1, 3)
    topo = (dna / f'chromo_topo_{step}.dat').read_text().splitlines()
    if (not len(xyz) or not np.isfinite(xyz).all() or len(topo) not in (2, 3)
            or topo[0].strip() != f'size={len(xyz)}'):
        raise ValueError('nonfinite or inconsistent chromosome coordinates')
    data = (dna / f'data.lammps_{step}').read_bytes()
    header, tail = data.split(b'Bonds #', 1)
    bonds, angles = tail.split(b'Angles #', 1)
    links = _section(header, b'bonds', bonds, 4)
    bends = _section(header, b'angles', angles, 5)
    edges = links[links[:, 1] == 1, 2:]
    if not len(edges) or edges.min() < 1 or edges.max() > len(xyz):
        raise ValueError('missing or out-of-range FENE edges')
    low, high = np.sort(edges, axis=1).T
    if np.any(low == high) or len(np.unique(low * (len(xyz)+1) + high)) != len(edges):
        raise ValueError('self-linked or duplicate FENE edges')
    if not len(bends) or bends[:, 2:].min() < 1 or bends[:, 2:].max() > len(xyz):
        raise ValueError('missing or out-of-range angle coordinates')
    lengths = np.linalg.norm(xyz[edges[:, 0]-1] - xyz[edges[:, 1]-1], axis=1)
    if not np.isfinite(lengths).all():
        raise ValueError('nonfinite FENE length')
    tip = angle_ok = None
    if len(topo) == 3:
        tip = int(topo[-1].split(',')[-2])
        expected = [1, tip-2, tip-1, tip]
        angle_ok = 3 <= tip <= len(xyz) and np.all(bends[:, 1:] == expected, axis=1).sum() == 1
    i, j = edges[lengths.argmax()]
    return dict(launch_s=step/STEPS_PER_SECOND, sha256=sha256(raw).hexdigest(),
                bonds=len(lengths), max_A=float(lengths.max()), max_i=int(i), max_j=int(j),
                above_warning=int((lengths > WARNING_A).sum()),
                over_limit=int((lengths >= LIMIT_A).sum()),
                tip=tip, angle_ok=None if tip is None else bool(angle_ok),
                printed=log.count('WARNING: FENE bond too long'),
                suppressed='All future warnings will be suppressed' in log,
                advisories=log.count('WARNING: Use special bonds'))


def inspect_steps(dna: Path, duration: int, loads: list):
    """The last background job may finish after the final whole-cell hook."""
    rows, errors, hashes = [], [], set()
    expected = list(range(UPDATE_S, duration + 1, UPDATE_S))
    if loads != expected:
        errors.append('missing, repeated or mistimed chromosome loads')
    steps = {s * STEPS_PER_SECOND or FIRST_STEP: s + UPDATE_S
             for s in range(0, duration, UPDATE_S)}
    expected_ids = {str(n) for n in steps}
    for name in dna.glob('log_*.log'):
        if name.stem[4:] not in expected_ids:
            errors.append(f'unexpected solver log {name.name}')
    for step, time in steps.items():
        try:
            row = read_step(dna, step)
        except (OSError, ValueError, IndexError) as exc:
            errors.append(f'step {step}: {exc}')
            continue
        row['evidence'] = 'raw'
        row['load_s'] = time if time in loads else None
        if row['sha256'] in hashes:
            errors.append(f'step {step}: repeated chromosome coordinates')
        hashes.add(row['sha256'])
        rows.append(row)
    return rows, errors


def local_file(path):
    """Skip cloud-only macOS placeholders only in explicit historical replay."""
    return path.is_file() and not (getattr(path.stat(), 'st_flags', 0) & 0x40000000)


def cross_check(dna: Path, rows):
    """Compare locally available raw jobs with their previously measured endpoints."""
    seen = set()
    for row in rows:
        step = round(row['launch_s'] * STEPS_PER_SECOND)
        files = [f'log_{step}.log', f'data.lammps_{step}', f'dna_monomers_{step}.bin',
                 f'chromo_topo_{step}.dat']
        row['evidence'] = 'saved'
        if not all(local_file(dna/name) for name in files):
            continue
        measured = read_step(dna, step)
        for key in ('bonds', 'printed', 'suppressed', 'over_limit', 'above_warning', 'angle_ok'):
            if row[key] is not None and measured[key] != row[key]:
                raise ValueError(f'step {step}: {key} disagrees with saved measurements')
        if abs(measured['max_A'] - row['max_A']) > 1e-6:
            raise ValueError(f'step {step}: bond length disagrees with saved measurements')
        if measured['sha256'] in seen:
            raise ValueError(f'step {step}: repeated chromosome coordinates')
        seen.add(measured['sha256'])
        row.update(measured, evidence='raw + saved')
