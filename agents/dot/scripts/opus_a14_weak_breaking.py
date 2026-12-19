"""Gross matter and a Cartan D obstruction in R1534; run against Opus bfa3284.

Default: exact modular projection for the reference lift, plus 65 sampled chiral
lifts with the fast norm-shell counter independently checked at the reference.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product

import numpy as np
import sympy as sp

# isort: split
from strings4d import front_a3 as fa

# isort: split
from strings4d import front_a9 as f

# isort: split
from strings4d import front_a12 as g

# isort: split
from strings4d import front_a14 as h

# isort: split
from strings4d import front_b11 as b

# isort: split
from strings4d.niemeier_completion import GluedModelNiemeier

SCALE = 144
REF = (4, 1, 2, 4, 5, 2)


def gross(e, a):
    """Keep both signs of helicity in the paired twisted cosets (not net index)."""
    hv = f._f(e.v_root(a))[0] @ e.h_map
    out = Counter()
    for k, mult in f.SECTORS:
        q, gram, gi, qgl = e.pre[k]
        y = mult * (hv @ qgl.T) @ gi
        for p in fa._short_shifted(gram, y, 2.0 + 1e-6):
            z = np.array(p, float) + y
            if abs(z @ gram @ z - 2) > 1e-7:
                continue
            xg = z @ q
            x = xg @ e.amb * SCALE
            lab = tuple(map(int, np.rint(x)))
            assert np.max(abs(x - lab)) < 1e-7
            xv = xg @ e.gl @ hv
            i = round(xv * SCALE)
            assert abs(xv * SCALE - i) < 1e-7
            ph = F(i % SCALE, SCALE)
            if k == 1:
                out[(5, lab)] += 1
                continue
            n = b.derived_states(k, ph)
            if k == 0:
                if ph:  # discard adjoint gauginos, not matter
                    out[(0, lab)] += n[F(1, 2)]
            elif k == 3:
                out[(3, lab)] += n[F(1, 2)]
            else:
                # +2V is the theta^2 coset; retain CPT partner in theta^4.
                out[(2, lab)] += n[F(1, 2)]
                out[(4, tuple(-u for u in lab))] += n[F(-1, 2)]
    return +out


def modular(e, a):
    sm = b.from_glued(GluedModelNiemeier(e.name, e.ku, e.kw, sp.eye(24)), list(e.v_root(a)))
    orb = fa.Orbifold(6, sm.gram_l, sm.gram_r, sm.action, sm.h, (), fa.Z6II_ANGLES, fa.Z6II_V)
    assert orb.closure_defect() < 1e-10
    spec = fa.spectrum(orb)
    ib = orb.I.basis
    m = (ib * (orb.gram_l - orb.gram_r) * ib.T).inv() * ib * sm.ambient * e.root_to_ortho
    out = Counter()
    for k, ss in spec.items():
        for (ch, r, _), n in ss.items():
            phase = sum(x*y for x, y in zip(r, orb.v, strict=True)) % 1
            if r[0] != F(1, 2) or (k == 0 and phase == 0):
                continue
            x = sp.Matrix([list(ch)]) * m * SCALE
            assert all(t.is_Integer for t in x)
            lab = tuple(map(int, x))
            if any(lab):
                out[(k, lab)] += n
    return out


def dynkin(x, roots):
    r = np.rint(roots*2).astype(int)
    assert np.max(abs(roots*2-r)) < 1e-8
    z = x @ r.T
    assert np.all(z % (2*SCALE) == 0)
    return z // (2*SCALE)


def verify(e, a, out, ref=False):
    s = e.spectrum(a)
    fac = h.simple_factors(s.roots)
    block = [p for k, p in fac if k == 'A2' and np.any(p[:, :8])]
    assert len(block) == 3
    x = np.array([v[1] for v in out])
    n = np.array(list(out.values()))
    ks = np.array([v[0] for v in out])
    assert sum(n) == 382
    assert np.all(np.sum(x*x, axis=1) == 2*SCALE*SCALE)
    gross_net = Counter()
    for (_, lab), m in out.items():
        gross_net[lab] += m
        gross_net[tuple(-t for t in lab)] -= m
    assert +gross_net == h.total_net(s)
    for c, w in permutations(block, 2):
        cx, wx = dynkin(x, c), dynkin(x, w)
        assert np.max(abs(cx)) == np.max(abs(wx)) == 1  # only 1,3,3bar, no adjoint
        assert np.all(n @ wx == 0)  # FI along weak Cartan impossible
        neutral = np.all(cx == 0, axis=1) & (wx[:, 0] == 0) & (wx[:, 1] != 0)
        cnt = Counter()
        for i in np.where(neutral)[0]:
            cnt[(int(ks[i]), int(wx[i, 1]))] += int(n[i])
        assert cnt in (Counter({(5, 1): 9}), Counter({(5, -1): 9}))
    if not ref:
        return
    c, w = block[:2]
    cx, wx = dynkin(x, c), dynkin(x, w)
    hidden = np.array([p[0] for k, p in fac if k == 'A1'])
    d = dynkin(x, hidden)
    assert len(hidden) == 3 and np.max(abs(d)) == 1
    assert list(n @ (d == 1)) == [18, 18, 18]
    ys = [y for y in h.hypercharge_search(e, s, tuple(c), w[0])['solutions'] if not any(y['anom'])]
    tc = (cx[:, 0] + 2*cx[:, 1]) % 3
    hist = Counter()
    for y in ys:
        yy = np.rint(y['y']*12).astype(int)
        assert np.max(abs(y['y']*12-yy)) < 1e-8
        assert F(int(yy @ yy), 72) == y['kY']
        assert np.all(yy @ np.rint(hidden*2).astype(int).T == 0)
        yv = x @ yy
        tq = next(tc[i] for i in range(len(x)) if wx[i, 0] == 1 and tc[i] and yv[i] == 288)
        phase = (yv+864*wx[:, 0]+(576 if tq == 1 else -576)*tc) % 1728
        frac = phase != 0
        assert np.all(cx[frac] == 0) and np.all(wx[frac] == 0)
        assert np.all(phase[frac] == 864)
        center = [v for v in product((0, 1), repeat=3) if np.all((phase-864*(d @ v)) % 1728 == 0)]
        assert len(center) == 1
        neutral = (yv == 0) & np.all(cx == 0, axis=1) & (wx[:, 0] == 0) & (wx[:, 1] != 0)
        assert int(n @ neutral) == 6
        hist[(y['kY'], int(n @ frac), sum(center[0]))] += 1
        print('Y', y['kY'], 'fractional', int(n @ frac), 'hidden center', center[0])
    assert hist == Counter({(F(11, 3), 32, 2): 3, (F(17, 3), 0, 0): 3, (F(35, 3), 32, 2): 3})


def main():
    e = g.leech_recipe_engine('E8^3/a')
    assert g.lift_profile(e, REF) == (81, ())
    out = modular(e, REF)
    assert out == gross(e, REF)
    verify(e, REF, out, ref=True)
    lifts = [tuple(map(int, a)) for a in g.sample(e, 80, seed=11)
             if g.lift_profile(e, a) == (81, ())]
    assert len(lifts) == len(set(lifts)) == 65
    for a in lifts:
        verify(e, a, gross(e, a))
    print('66 chiral lifts, 396 ordered colour/weak choices; one-sided weak singlets')


if __name__ == '__main__':
    main()
