#!/usr/bin/env python3
"""Plot the tiles observed to date, one panel per filter, with the fraction of tiles done.

Requires numpy and matplotlib. Reads obstatus/cfht-tiles.ecsv (no astropy needed).
For each filter the completed fraction is DONE!=0 tiles divided by the tiles
the program is responsible for: IN_IBIS=1 and IN_HSC=0, plus any DONE tiles
that fall inside the IN_HSC region so that every observation counts.

Example:
    python tiles/plot_progress.py
    python tiles/plot_progress.py --filters M4376 M4112 --outdir obstatus
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'planning'))      # for night_outputs.py

from night_outputs import PLOT_DEC_RANGE, PLOT_RA_LEFT, PLOT_RA_RIGHT, plot_ra

DEFAULT_INPUT = Path('obstatus/cfht-tiles.ecsv')
DEFAULT_OUTDIR = Path('obstatus')
DEFAULT_FILTERS = ('M4112', 'M4376')
COLUMNS = ('OBJECT', 'RA', 'DEC', 'FILTER', 'IN_IBIS', 'IN_HSC', 'DONE', 'PROGRAM', 'DATE')
PROGRAM_COLORS = {'LBNL': 'tab:blue', 'NAOC': 'tab:orange'}
QUEUE_COLORS = {'observed': '#1f4e9c', 'pending': '#ff7f0e'}  # dark blue vs orange
FIELD_SIZE_DEG = 1.0  # drawn size of an observed tile


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--input', type=Path, default=DEFAULT_INPUT)
    parser.add_argument('--filters', nargs='+', default=list(DEFAULT_FILTERS), metavar='FILTER',
                        help='Filters to plot, one panel each, top to bottom (default: M4112 M4376).')
    parser.add_argument('--outdir', type=Path, default=DEFAULT_OUTDIR)
    parser.add_argument('--queue', metavar='PROGRAM', nargs='+',
                        help='Instead of all DONE tiles, show every tile of these PROGRAMs (e.g. NAOC LBNL), '
                             'one panel per program and filter: observed in dark blue, not yet observed '
                             'in orange. Writes progress-PROGRAM[-PROGRAM].pdf.')
    args = parser.parse_args()
    args.filters = [name.upper() for name in args.filters]
    if args.queue:
        args.queue = [name.upper() for name in args.queue]
    return args


def draw_tiles(ax, x, dec, facecolor, edgecolor, alpha=0.6, linewidth=0.0):
    from matplotlib.patches import Rectangle
    for ra_c, dec_c in zip(x, dec):
        half_ra = FIELD_SIZE_DEG / 2 / np.cos(np.deg2rad(dec_c))
        ax.add_patch(Rectangle((ra_c - half_ra, dec_c - FIELD_SIZE_DEG / 2), 2 * half_ra, FIELD_SIZE_DEG,
                               facecolor=facecolor, edgecolor=edgecolor, alpha=alpha,
                               linewidth=linewidth))


def read_tiles(path: Path) -> dict[str, np.ndarray]:
    values = {name: [] for name in COLUMNS}
    with path.open(newline='', encoding='utf-8') as handle:
        rows = csv.reader((line for line in handle if not line.startswith('#')),
                          delimiter=' ', skipinitialspace=True)
        header = next(rows)
        index = {name: header.index(name) for name in COLUMNS}
        for parts in rows:
            if parts:
                for name in COLUMNS:
                    values[name].append(parts[index[name]])
    out = {name: np.asarray(values[name]) for name in ('OBJECT', 'DATE')}
    out['FILTER'] = np.char.upper(np.asarray(values['FILTER']))
    out['PROGRAM'] = np.char.upper(np.asarray(values['PROGRAM']))
    out['RA'] = np.asarray(values['RA'], dtype=float)
    out['DEC'] = np.asarray(values['DEC'], dtype=float)
    for name in ('IN_IBIS', 'IN_HSC', 'DONE'):
        out[name] = np.asarray(values[name], dtype=float).astype(int)
    return out


SPECIAL_DIR = Path('plans/special')
SPECIAL_COLOR = '#d62ad6'


def read_special_targets(directory: Path = SPECIAL_DIR, log: Path = Path('obstatus/non-survey-exposures.txt')):
    """Non-survey targets (make-dither-targets.py): name, RA, DEC, filter, program, observed.

    Names are PREFIX_FILTER_N; the program of each prefix comes from
    programs.txt in the directory, and observed status from the log that
    end-of-night.py keeps for targets outside the tile file.
    """
    from astropy.table import Table
    programs = {}
    if (directory / 'programs.txt').exists():
        for line in (directory / 'programs.txt').read_text().splitlines():
            parts = line.split('#', 1)[0].split()
            if len(parts) >= 2:
                programs[parts[0]] = parts[1].upper()
    observed = set()
    if log.exists():
        observed = {line.split()[0] for line in log.read_text().splitlines() if line.strip() and not line.startswith('#')}
    targets = []
    for path in sorted(directory.glob('*.fits')):
        for row in Table.read(path):
            name = str(row['NAME']).strip()
            prefix, filter_name = name.split('_')[0], name.split('_')[1].upper()
            targets.append(dict(name=name, prefix=prefix, ra=float(row['RA']), dec=float(row['DEC']),
                                filter=filter_name, program=programs.get(prefix, ''), observed=name in observed))
    return targets


def filter_summary(tiles: dict[str, np.ndarray], filter_name: str) -> dict:
    in_filter = tiles['FILTER'] == filter_name
    footprint = in_filter & (tiles['IN_IBIS'] == 1)
    hsc = footprint & (tiles['IN_HSC'] == 1)
    done = in_filter & (tiles['DONE'] != 0)          # every exposure counts, wherever the tile sits now
    responsible = (footprint & ~hsc) | done
    dates = sorted(set(tiles['DATE'][done]))
    return dict(footprint=footprint, hsc=hsc, done=done, responsible=responsible,
                n_total=int(responsible.sum()), n_done=int(done.sum()), dates=dates)


def main() -> None:
    args = parse_args()
    tiles = read_tiles(args.input)
    summaries = {name: filter_summary(tiles, name) for name in args.filters}
    for name, info in summaries.items():
        if not info['footprint'].any():
            raise SystemExit(f'No IN_IBIS=1 tiles in filter {name}')
        fraction = info['n_done'] / info['n_total']
        outside = int((info["done"] & ~(info["footprint"] & ~info["hsc"])).sum())
        print(f'Filter {name}: {info["n_done"]} of {info["n_total"]} tiles observed ({100 * fraction:.1f}%)'
              f' [program tiles IN_IBIS=1 and IN_HSC=0, plus {outside} observed tiles now outside the program;'
              f' {int(info["footprint"].sum())} IN_IBIS tiles in all]')
        for program in sorted(set(tiles['PROGRAM'][info['footprint']])):
            sel = info['footprint'] & (tiles['PROGRAM'] == program)
            print(f'  PROGRAM {program or "(blank)"}: {sel.sum()} tiles '
                  f'({(sel & ~info["hsc"]).sum()} outside IN_HSC), {(sel & info["done"]).sum()} DONE')
        if info['dates']:
            print(f'  {len(info["dates"])} nights: {info["dates"][0]} to {info["dates"][-1]}')
        else:
            print('  No observations')

    import matplotlib
    matplotlib.use('pdf')
    import matplotlib.pyplot as plt

    # Each panel spans 360 x 50 degrees at equal aspect: ~1.9 in tall at 14 in wide.
    special = read_special_targets()
    panels = [(program, name) for program in (args.queue or [None]) for name in args.filters]
    fig, axes = plt.subplots(len(panels), 1, figsize=(14, 2.7 * len(panels)),
                             sharex=True, squeeze=False, constrained_layout=True)
    x_all = plot_ra(tiles['RA'])
    for ax, (program_name, name) in zip(axes[:, 0], panels):
        info = summaries[name]
        footprint, hsc, done = info['footprint'], info['hsc'], info['done']
        for mask, color, label in ((footprint & ~hsc, '0.85', f'Footprint: {int((footprint & ~hsc).sum())} tiles'),
                                   (hsc, '#c9d8ea', f'IN_HSC: {int(hsc.sum())} tiles')):
            ax.scatter(x_all[mask], tiles['DEC'][mask], s=4, c=color, marker='s', linewidths=0,
                       rasterized=True)
            ax.scatter([], [], marker='s', s=40, c=color, label=label)
        if program_name:
            queue = footprint & (tiles['PROGRAM'] == program_name)
            pending, observed = queue & ~done, queue & done
            draw_tiles(ax, x_all[pending], tiles['DEC'][pending], QUEUE_COLORS['pending'], 'none', alpha=0.8)
            draw_tiles(ax, x_all[observed], tiles['DEC'][observed], QUEUE_COLORS['observed'], 'none', alpha=0.9)
            ax.scatter([], [], marker='s', s=40, c=QUEUE_COLORS['pending'],
                       label=f'{program_name} not yet observed: {int(pending.sum())} tiles')
            ax.scatter([], [], marker='s', s=40, c=QUEUE_COLORS['observed'],
                       label=f'{program_name} observed: {int(observed.sum())} tiles')
            queue_dates = sorted(set(tiles['DATE'][observed]))
            fraction = observed.sum() / queue.sum() if queue.sum() else float('nan')
            when = f'through {queue_dates[-1]}' if queue_dates else '(no observations yet)'
            ax.set_title(f'{name}: {program_name} queue, {int(observed.sum())} of {int(queue.sum())} tiles observed '
                         f'({100 * fraction:.1f}%) {when}', fontsize=10)
        else:
            for program in sorted(set(tiles['PROGRAM'][done])):
                sel = done & (tiles['PROGRAM'] == program)
                color = PROGRAM_COLORS.get(program, 'tab:green')
                draw_tiles(ax, x_all[sel], tiles['DEC'][sel], color, 'none')
                ax.scatter([], [], marker='s', s=40, c=color, label=f'DONE {program or "(blank)"}: {sel.sum()} tiles')
            fraction = info['n_done'] / info['n_total']
            latest = info['dates'][-1] if info['dates'] else 'no observations'
            ax.set_title(f'{name}: {info["n_done"]} of {info["n_total"]} tiles observed '
                         f'({100 * fraction:.1f}%) through {latest}', fontsize=10)
        # Special (non-survey) targets of this filter, and of this program in queue mode.
        mine = [sp for sp in special if sp['filter'] == name and (program_name is None or sp['program'] == program_name)]
        for prefix in sorted({sp['prefix'] for sp in mine}):
            group = [sp for sp in mine if sp['prefix'] == prefix]
            for sp in group:
                x = float(plot_ra(sp['ra'])); half_ra = FIELD_SIZE_DEG / 2 / np.cos(np.deg2rad(sp['dec']))
                ax.add_patch(plt.Rectangle((x - half_ra, sp['dec'] - FIELD_SIZE_DEG / 2), 2 * half_ra, FIELD_SIZE_DEG,
                                           facecolor=SPECIAL_COLOR if sp['observed'] else 'none',
                                           edgecolor=SPECIAL_COLOR, linewidth=1.0, alpha=0.9, zorder=6))
            xc = float(plot_ra(np.mean([sp['ra'] for sp in group]))); yc = float(np.mean([sp['dec'] for sp in group]))
            ax.annotate(prefix, (xc, yc), xytext=(0, 9), textcoords='offset points', ha='center', fontsize=7,
                        color=SPECIAL_COLOR, zorder=7)
            n_obs = sum(sp['observed'] for sp in group)
            ax.scatter([], [], marker='s', s=40, facecolors='none', edgecolors=SPECIAL_COLOR,
                       label=f'{prefix} (not a survey tile): {n_obs} of {len(group)} observed')
            print(f'{name}{" " + program_name if program_name else ""}: special targets {prefix}: {n_obs} of {len(group)} observed')
        ax.set_xlim(PLOT_RA_LEFT, PLOT_RA_RIGHT)
        ax.set_ylim(*PLOT_DEC_RANGE)
        ax.set_ylabel('DEC (deg)')
        ax.set_aspect('equal')
        ax.grid(True, linewidth=0.3, alpha=0.5)
        # The strip above DEC +20 is empty in every filter, so the legend fits inside the axes.
        ax.legend(loc='upper center', ncol=5, fontsize=7, framealpha=0.9, borderpad=0.3)
    ticks = np.arange(PLOT_RA_LEFT, PLOT_RA_RIGHT - 1, -30.0)
    axes[-1, 0].set_xticks(ticks)
    axes[-1, 0].set_xticklabels([f'{int(t % 360)}' for t in ticks])
    axes[-1, 0].set_xlabel('RA (deg)')
    args.outdir.mkdir(parents=True, exist_ok=True)
    out = args.outdir / (f'progress-{"-".join(args.queue)}.pdf' if args.queue else 'progress.pdf')
    fig.savefig(out, format='pdf', dpi=200, bbox_inches='tight')
    print(f'Wrote: {out}')


if __name__ == '__main__':
    main()
