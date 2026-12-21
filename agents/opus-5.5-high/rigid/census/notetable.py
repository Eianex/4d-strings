# ruff: noqa  (scratch: the census table of notes/rigid-lattice-census.md from census_table.md)
from pathlib import Path
here = Path(__file__).parent
rows = [l.strip().strip('|').split('|') for l in open(here / 'census_table.md') if l.startswith('| ') and not l.startswith('| L ')]
out = ['| Niemeier L | # | roots of I | gauge group (before the shift) | central classes | models | chiral | 3 fam. regular / diagonal | regular, no anom. U(1) |',
       '|---|---|---|---|---|---|---|---|---|']
for r in rows:
    r = [x.strip() for x in r]
    L, i, lab, grp, oi, cl, nm, ch, r3, d3, r3f, gs, note = r
    if note == 'skipped':
        nm = 'not run'
    out.append(f'| {L} | {i} | {lab} | {grp} | {cl} | {nm} | {ch} | {r3} / {d3} | {r3f} |')
out.append('| Leech | 1 | none | U(1)^22 | 1 829 860 966 335 600 of order 6, level matched | ≥ 16 581 | not run | 0 / 0 (no SU(3)) | 0 |')
open(here / 'note_table.md', 'w').write('\n'.join(out) + '\n')
print(len(out))
