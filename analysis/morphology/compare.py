"""Compare fresh Phase 3C cells or inspect archived regression controls on the Mac."""
import argparse
import csv
import json
from pathlib import Path
from statistics import median

import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np

from . import audit, chromosome, replay, study

GLUCOSE = ('glc__D_e', 'GLCpts4', 'Sub1')
PALETTE = ('#14786e', '#c6572d', '#4469ab', '#835496', '#89710c', '#317f99')


def _cohort(runs):
    if len({r.run_id for r in runs}) != len(runs):
        raise ValueError('duplicate run ID')
    valid = [r for r in runs if r.eligible]
    if len({r.manifest['dna_seed'] for r in valid}) != len(valid):
        raise ValueError('duplicate DNA seed in study cohort')
    study_cells = [r for r in runs if r.condition in ('reference', 'glucose_half')
                   and r.source == 'raw' and not r.errors and r.manifest]
    for r in study_cells:
        first = study_cells[0]
        if any(r.manifest[k] != first.manifest[k] for k in ('wcm_revision', 'code_sha256')):
            raise ValueError('mixed software revisions or code hashes')
        if r.bindings.keys() != first.bindings.keys():
            raise ValueError('reaction parameter mappings differ')
        diff = {k for k in r.bindings if first.bindings[k] != r.bindings[k]}
        if diff != ({GLUCOSE} if first.condition != r.condition else set()):
            raise ValueError('unexpected difference between active ODE parameters')
    return valid


def summarize(runs):
    valid = _cohort(runs)
    result = []
    for label in sorted({r.condition for r in runs}):
        attempts = [r for r in runs if r.condition == label]
        group = [r for r in valid if r.condition == label]
        row = dict(condition=label, attempted=len(attempts), valid=len(group),
                   flagged=sum(bool(r.flags) for r in attempts), excluded=len(attempts)-len(group),
                   censored=sum(r.metrics['expansion_status']=='censored' for r in group),
                   expanded=sum(r.metrics['expansion_status']=='observed' for r in group))
        for prefix in ('', 'unflagged_'):
            def values(condition):
                return [r.metrics['growth_900_pct'] for r in valid if r.condition == condition
                        and (not prefix or not r.flags)]
            data = values(label)
            reference = values('reference')
            row[prefix+'n'] = len(data)
            row[prefix+'median_pct'] = median(data) if data else None
            row[prefix+'delta_pp'] = (median(data)-median(reference)
                                      if data and reference and label == 'glucose_half' else None)
        data = [r.metrics['growth_900_pct'] for r in group]
        row.update(min_pct=min(data, default=None), max_pct=max(data, default=None))
        result.append(row)
    return result


def _csv(path, rows):
    rows = list(rows)
    if not rows:
        return
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open('x', newline='', encoding='utf-8') as out:
        writer = csv.DictWriter(out, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: json.dumps(v) if isinstance(v, list) else v for k, v in row.items()})


def _caption(r):
    if r.errors:
        return 'excluded'
    if r.condition == 'historical':
        return 'historical'
    if r.eligible:
        return r.condition + (' • flagged' if r.flags else '')
    return 'short check' if r.duration < audit.TARGET else 'diagnostic'


def _curves(runs, out):
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.7), facecolor=replay.PAPER)
    fig.subplots_adjust(top=.77-.033*((len(runs)-1)//3), left=.083, bottom=.09,
                        right=.964, hspace=.50, wspace=.23)
    title = 'Study cells' if any(r.eligible for r in runs) else 'Archive diagnostics'
    fig.text(.065, .935, f'Syn3A   /   {title}', size=20, weight='bold', color=replay.INK)
    fig.text(.065, .89, 'One trace per cell. Circles mark the first confirmed membrane expansion.',
             color=replay.MUTED, size=11)
    titles = ['Membrane area change (%)', 'Volume (aL)', 'Estimated lobe radius (nm)',
              'Longest saved FENE bond (Å)']
    for ax, name in zip(axes.flat, titles):
        ax.set_title(name, loc='left', color=replay.INK, weight='bold', pad=9)
        ax.set_facecolor(replay.PAPER)
        ax.grid(axis='y', color='#d6e3e7')
        ax.spines[:].set_visible(False)
        ax.set_xlabel('Simulated time (s)', color=replay.MUTED)
        ax.tick_params(colors=replay.MUTED, length=0, pad=6)
        ax.ticklabel_format(useOffset=False)
    bonds = axes[1, 1]
    for y, color in [(chromosome.WARNING_A, '#a67e16'), (chromosome.LIMIT_A, '#a33d46')]:
        bonds.axhline(y, color=color, lw=1, ls='--')
    handles = []
    for i, r in enumerate(runs):
        color = PALETTE[i % len(PALETTE)]
        style = dict(color=color, linewidth=1.65, linestyle='--' if r.errors else '-')
        label = f'{r.run_id}  ·  {_caption(r)}'
        handles.append(plt.Line2D([], [], label=label, **style))
        frames = r.frames
        if frames:
            times = np.array([f.time_s for f in frames])
            growth = [100*(f.area_nm2/frames[0].area_nm2-1) for f in frames]
            gap = 4 if r.metrics.get('counts_source') == 'archived geometry' else 1
            for ax, y in zip(axes.flat, (growth, [f.volume_nm3/1e6 for f in frames],
                                        [f.radius_nm for f in frames])):
                for indices in np.split(np.arange(len(times)), np.flatnonzero(np.diff(times)>gap)+1):
                    ax.plot(times[indices], np.asarray(y)[indices], **style)
            event = r.metrics['expansion_s']
            if event in times:
                axes[0, 0].scatter(event, growth[list(times).index(event)], facecolor='white',
                                   edgecolor=color, linewidth=2, zorder=5)
        steps = [s for s in r.steps if s['load_s'] is not None]
        bonds.scatter([s['load_s'] for s in steps], [s['max_A'] for s in steps],
                      color=color, s=10, alpha=.8)
        for s in steps:
            if s['over_limit']:
                bonds.annotate(f"{s['load_s']:g} s  /  {s['max_A']:.2f} Å",
                               (s['load_s'], s['max_A']), xytext=(6,-10),
                               textcoords="offset points", color=color, fontsize=9)
    fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(.055, .873),
               ncol=min(3, len(runs)), frameon=False, fontsize=9)
    fig.text(.96, .015, 'Dashed bond guides at 48.38 Å and 51 Å   •   Loaded endpoints only',
             ha='right', color=replay.MUTED, fontsize=9)
    fig.savefig(out/'comparison.png', dpi=155, bbox_inches='tight')
    plt.close(fig)


def _components(runs, out):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.7), facecolor=replay.PAPER)
    handles = []
    for i, r in enumerate(runs):
        if not r.frames or not r.frames[0].from_counts:
            continue
        t = np.array([f.time_s for f in r.frames])
        style = dict(color=PALETTE[i % len(PALETTE)], ls='--' if r.errors else '-')
        handles.append(plt.Line2D([], [], label=f'{r.run_id}  ·  {_caption(r)}', **style))
        for ax, key in zip(axes, ('lipid_nm2', 'protein_nm2')):
            values = np.array([getattr(f, key) for f in r.frames])
            for idx in np.split(np.arange(len(t)), np.flatnonzero(np.diff(t)>1)+1):
                ax.plot(t[idx], values[idx]-values[0], **style)
    if handles:
        for ax, name in zip(axes, ('Lipid', 'Protein')):
            ax.set_title(f'{name} area change (nm²)', loc='left', weight='bold', color=replay.INK)
            ax.set_xlabel('Simulated time (s)', color=replay.MUTED)
            ax.set_facecolor(replay.PAPER)
            ax.spines[:].set_visible(False)
            ax.grid(axis='y', color='#d6e3e7')
            ax.tick_params(colors=replay.MUTED, length=0)
        fig.suptitle('Membrane contributions since the initial frame', color=replay.INK,
                     weight='bold', fontsize=15)
        fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(.5,.91),
                   ncol=min(3, len(handles)), frameon=False, fontsize=9)
        fig.subplots_adjust(top=.72, bottom=.15, wspace=.25)
        fig.savefig(out/'area_components.png', dpi=150, bbox_inches='tight')
    plt.close(fig)


def _events(group, out, duration):
    observed = [r for r in group if r.metrics['expansion_status'] == 'observed']
    if not observed:
        return
    fig, axes = plt.subplots(len(observed), 3, figsize=(9, 2.65*len(observed)+1),
                             facecolor=replay.PAPER, squeeze=False)
    fig.suptitle('First grid expansion   /   saved central sections',
                 color=replay.INK, fontsize=15, weight='bold')
    fig.subplots_adjust(left=.29, right=.97, top=1-.9/fig.get_figheight(), hspace=.35)
    for i, r in enumerate(observed):
        t = r.metrics['expansion_s']
        before = r.masks[max(s for s in r.masks if s<t)]
        after = r.masks[t]
        difference = before.astype(int)+2*after
        labels = (f'{t-1:g} s', f'{t:g} s', 'Lost  /  gained  /  shared')
        for j, (ax, m) in enumerate(zip(axes[i], (before, after, difference))):
            colors = [replay.PAPER, replay.TEAL] if j<2 else [replay.PAPER, '#c6572d', '#14786e', '#14334a']
            ax.imshow(m, interpolation='nearest', origin='lower', cmap=ListedColormap(colors),
                      vmin=0, vmax=len(colors)-1)
            ax.set(xlim=(m.shape[1]/2-26, m.shape[1]/2+26), ylim=(m.shape[0]/2-26, m.shape[0]/2+26))
            ax.set_title(labels[j], fontsize=10, color=replay.INK)
            ax.axis('off')
        axes[i, 0].text(-.12, .5, f'{r.run_id}\n{_caption(r)}', ha='right', va='center',
                        transform=axes[i, 0].transAxes, color=replay.INK)
    fig.text(.62,.025,'Orange = lost    •    Teal = gained    •    Navy = shared', ha='center',
             color=replay.MUTED, size=10)
    fig.savefig(out/f'expansion_{duration}s.png', dpi=155, bbox_inches='tight')
    plt.close(fig)


def _sections(runs, out):
    """Synchronize within equal-duration groups, with a common extent per group."""
    for duration in sorted({r.duration for r in runs}):
        group = [r for r in runs if r.duration == duration and r.masks and r.frames
                 and r.metrics['expansion_status'] != 'unknown']
        if not group:
            continue
        _events(group, out, duration)
        common = sorted(set.intersection(*({f.time_s for f in r.frames if f.time_s.is_integer()}
                                           for r in group)))
        if not common:
            continue
        stamps = [common[i] for i in np.unique(np.linspace(0, len(common)-1, 4).round().astype(int))]
        extent = max(f.radius_nm+f.half_separation_nm for r in group for f in r.frames)*1.2
        for measured in (True, False):
            fig, axes = plt.subplots(len(group), len(stamps), squeeze=False,
                                     figsize=(10, 2*len(group)+1.45), facecolor=replay.PAPER)
            label = 'Saved membrane sections' if measured else 'Reconstructed sections from counts'
            if not measured and any(r.metrics.get('counts_source') == 'archived geometry' for r in group):
                label = 'Continuous sections from recorded geometry and counts'
            fig.suptitle(label, fontsize=15, weight='bold', color=replay.INK, y=.97)
            fig.subplots_adjust(left=.255, right=.98, bottom=.07, top=1-1/(2*len(group)+1.45))
            for i, r in enumerate(group):
                frames = {f.time_s: f for f in r.frames}
                for j, t in enumerate(stamps):
                    ax = axes[i,j]
                    if measured:
                        m = r.masks[max(s for s in r.masks if s<=t)]
                        ax.imshow(m, interpolation='nearest', origin='lower',
                                  cmap=ListedColormap([replay.PAPER, replay.TEAL]), vmin=0, vmax=1)
                        ax.set(xlim=(m.shape[1]/2-30, m.shape[1]/2+30),
                               ylim=(m.shape[0]/2-30, m.shape[0]/2+30))
                        ax.axis('off')
                    else:
                        replay.draw_slice(ax, frames[t], extent)
                    if not i:
                        ax.set_title(f'{t:g} s', color=replay.MUTED)
                    if not j:
                        ax.text(-.12, .5, f'{r.run_id}\n{_caption(r)}', ha='right', va='center',
                                transform=ax.transAxes, color=replay.INK, fontsize=10)
            name = 'membranes' if measured else 'sections'
            fig.savefig(out/f'{name}_{duration}s.png', dpi=150, bbox_inches='tight')
            plt.close(fig)


def write_report(runs, output):
    if not runs:
        raise ValueError('no runs')
    summary = summarize(runs)
    output = Path(output)
    study._protect_inputs(output, audit.ROOT/'input_data')
    output.mkdir(parents=True, exist_ok=False)
    rows = [r.report() for r in runs]
    (output/'quality.json').write_text(json.dumps(rows, indent=2, allow_nan=False)+'\n')
    _csv(output/'cells.csv', rows)
    _csv(output/'conditions_summary.csv', summary)
    _csv(output/'chromosome_updates.csv', (dict(run_id=r.run_id, **s) for r in runs for s in r.steps))
    _csv(output/'trajectories.csv', (
        dict(run_id=r.run_id, time_s=f.time_s, area_nm2=f.area_nm2, volume_nm3=f.volume_nm3,
             radius_nm=f.radius_nm, lipid_nm2=f.lipid_nm2, protein_nm2=f.protein_nm2,
             half_separation_nm=f.half_separation_nm, source=f.source)
        for r in runs for f in r.frames))
    _curves(runs, output)
    _components(runs, output)
    _sections(runs, output)


def compare_runs(run_dirs, output, *, archived=False):
    runs = [audit.audit_run(d, archived=archived) for d in run_dirs]
    write_report(runs, output)
    return runs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archives', nargs='+', type=Path)
    parser.add_argument('-o', '--output', required=True, type=Path)
    parser.add_argument('--saved-legacy', action='store_true',
                        help='use historical grid snapshots and bond tables for legacy runs only')
    args = parser.parse_args()
    runs = compare_runs(args.archives, args.output, archived=args.saved_legacy)
    for r in runs:
        print(r.run_id, _caption(r), *r.errors, *r.flags, sep=' | ')
    print(f'{sum(r.eligible for r in runs)} eligible cells. Reports in {args.output}')
    if any(r.errors for r in runs):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
