# ruff: noqa  (scratch: summary of walls.pkl for the note)
import pickle
from collections import Counter
from pathlib import Path
here = Path(__file__).parent
w = pickle.load(open(here / 'walls.pkl', 'rb'))
t = pickle.load(open(here / 'three_family.pkl', 'rb'))
print('models with walls data', len(w), 'of', len(t))
c = Counter()
for (name, pi, a), v in w.items():
    for tag, cond in [('all', True), ('noU1', not v['anomalous'])]:
        if not cond:
            continue
        c[tag, 'models'] += 1
        c[tag, 'gg'] += v['gg'] > 0
        c[tag, 'gg_break'] += v['gg_break'] > 0
        c[tag, 'ps_any'] += v['ps_any'] > 0
        c[tag, 'ps_pair'] += v['ps_pair'] > 0
        c[tag, 'gg_break_and_ps_pair'] += v['gg_break'] > 0 and v['ps_pair'] > 0
        c[tag, 'none'] += v['gg'] == 0 and v['ps_any'] == 0
for k in sorted(c):
    print(k, c[k])
print('\nno anomalous U(1), with flags:')
for (name, pi, a), v in sorted(w.items()):
    if not v['anomalous'] and (v['gg_break'] or v['ps_pair'] or v['gg']):
        print(f"| {name} | {pi} | {v['label']} | {a} | {v['nfields']} | {v['n_emb']} | {v['gg']} | {v['gg_break']} | {v['ps_any']} | {v['ps_pair']} |")
print('\nby lattice (all): models, gg_break, ps_pair')
bl = Counter(); bg = Counter(); bp = Counter()
for (name, pi, a), v in w.items():
    bl[name] += 1; bg[name] += v['gg_break'] > 0; bp[name] += v['ps_pair'] > 0
for n in bl:
    print(n, bl[n], bg[n], bp[n])
