#!/usr/bin/env python
"""Move the unobserved tiles of one program to another program in the tile catalog.

The tiles with PROGRAM = --from and DONE = 0 are relabelled PROGRAM = --to, and
their names are written to --out (one per line, with RA and DEC), ready for
remove-targets.py to take them out of the first program's Kealahou queue:

    python tiles/relabel-unobserved.py --from NAOC --to LBNL --out plans/special/naoc-to-lbnl-2026-11-27.names --apply
    python kealahou/remove-targets.py --run-id NAOC --inactive --names-file plans/special/naoc-to-lbnl-2026-11-27.names

Without --apply the catalog is not changed (the names file is still written).
Observed tiles (DONE > 0) keep their label. Targets that are not in the catalog
(e.g. the COSMOS_<filter>_<n> dither targets) are not touched. Update the
catalog from the latest exposures first, so that DONE is current.
"""
import argparse
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--from', dest='from_program', default='NAOC')
    parser.add_argument('--to', dest='to_program', default='LBNL')
    parser.add_argument('--input', type=Path, default=Path('obstatus/cfht-tiles.ecsv'))
    parser.add_argument('--out', type=Path, required=True, help='names file to write')
    parser.add_argument('--apply', action='store_true', help='relabel the tiles in the catalog')
    args = parser.parse_args()

    lines, chosen, col = [], [], None
    with args.input.open(encoding='utf-8') as handle:
        for line in handle:
            if not line.startswith('#'):
                parts = line.rstrip('\n').split(' ')
                if col is None:
                    col = {name: i for i, name in enumerate(parts)}
                elif parts[col['PROGRAM']] == args.from_program and float(parts[col['DONE']]) == 0:
                    chosen.append((parts[col['OBJECT']], float(parts[col['RA']]), float(parts[col['DEC']]), parts[col['FILTER']]))
                    parts[col['PROGRAM']] = args.to_program
                    line = ' '.join(parts) + '\n'
            lines.append(line)
    filters = sorted({c[3] for c in chosen})
    print(f'{len(chosen)} unobserved {args.from_program} tiles ({", ".join(filters) or "none"})')
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open('w', encoding='utf-8') as handle:
        handle.write(f'# {len(chosen)} unobserved tiles (DONE=0) relabelled {args.from_program} -> {args.to_program}; '
                     f'to be set INACTIVE in the {args.from_program} queue\n')
        for name, ra, dec, _ in sorted(chosen, key=lambda c: c[1]):
            handle.write(f'{name} {ra:.3f} {dec:.3f}\n')
    print(f'Wrote: {args.out}')
    if args.apply:
        args.input.write_text(''.join(lines), encoding='utf-8')
        print(f'Relabelled {len(chosen)} tiles {args.from_program} -> {args.to_program} in {args.input}')


if __name__ == '__main__':
    main()
