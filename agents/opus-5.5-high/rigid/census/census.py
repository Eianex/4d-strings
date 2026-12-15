# ruff: noqa  (scratch census driver)
"""Run strings4d.rigid_lattice_census.plane_census on the given Niemeier lattices; writes
census_<name>.pkl and prints the plane orbits. Usage: python census.py NAME [NAME...]"""
import sys, time, pickle
from pathlib import Path
import strings4d.rigid_lattice_census as C
here = Path(__file__).parent
for name in sys.argv[1:]:
    t = time.time()
    r = C.plane_census(name)
    pickle.dump(r, open(here / f"census_{name.replace('^', '')}.pkl", 'wb'))
    print(name, 'G', r['G'], 'N2', r['N2'], 'u-orbits', r['u_orbits'], 'plane orbits', len(r['planes']),
          'CERTIFIED' if r['certified'] else 'FAILED', f'{time.time()-t:.0f}s', flush=True)
    for p in r['planes']:
        print('   ', p['label'], '| |O(I)|', p['O_I'], '| planes', p['orbit'], flush=True)
