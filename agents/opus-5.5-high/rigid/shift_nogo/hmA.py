# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
import alib, hit, hmilp, sys, time, pickle
import test_rigid_vi_three as vt
import test_rigid_vi_nonabelian as vn
name = sys.argv[1]
e = alib.emb(name)
cc, sr = pickle.load(open(f'{alib._S}/cent_{name}.pkl', 'rb'))
gam = [G for _, G in hit.setup(e)]
tgram = [[vt._ip(a, b) for b in e.t] for a in e.t]
t = time.time()
import orb
out = hmilp.run(e.eff, len(e.t), vn._groups(e), gam, e.L, sr, tgram, orbit=lambda c: orb.orbit(e, c, sr, cap=3000),
                log=lambda s: print(round(time.time() - t), s, flush=True))
print('RESULT', name, out[0], out[1], 'cuts', len(out[2]), round(time.time() - t), flush=True)
if out[0] == 'found':
    for R in out[3]:
        print('  Y-system', [[str(x) for x in r] for r in R])
pickle.dump(out, open(f'{alib._S}/hm_{name}.pkl', 'wb'))
