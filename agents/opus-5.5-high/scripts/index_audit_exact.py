"""The exact modular engine with all 22 left charges, for models on the lattices of det 192.

There the left twist is the shift V = h + sum a_i / 4, so strings4d.front_a3.Orbifold runs with the
trivial left rotation: a second frame of the same orbifold, where nothing is projected out.

DIR T:I ...    engine against index_audit_rank22, sector by sector; N, tachyons, Green-Schwarz,
                      number of vectors
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE DIR T:I ...
"""

import sys
import time
from collections import Counter
from fractions import Fraction as Fr

import e6_next_class as nc
import index_audit_rank22 as r22
import numpy as np
import sympy as sp
from e6_z6i_models import Quotient

from strings4d import front_a3 as fa
from strings4d import niemeier_e6 as ne
from strings4d.front_b19 import GeneralGluedModel


def plain_model(case):
    """e6_next_class.model with the left rotation left out."""
    u, v = sp.zeros(1, 24), sp.zeros(1, 24)
    at = 12 if case == "A" else 18
    u[at + 1], v[at + 3] = 1, 1
    m = GeneralGluedModel(ne.niemeier_e6_basis(), ne.LEFT_FORM, sp.eye(24), u, v, nc.C,
                          ne.weyl_class(nc.RIGHT["Z6-I"]))
    assert m.is_even_unimodular() and m.preserved()
    return m


def orbifold(x, h):
    """Orbifold of the class h (24 ambient coordinates) of the lattice x = Lift(t)."""
    m = plain_model(x.case)
    d = np.round(216 * x.lat.delta).astype(int)
    if d.any():
        m = Quotient(m, d.tolist(), x.lat.m)
    v = [sp.Rational(*Fr(float(z)).limit_denominator(864).as_integer_ratio()) for z in h + x.rho]
    assert max(abs(float(a) - b) for a, b in zip(v, h + x.rho, strict=True)) < 1e-9
    ang, tw = nc.TWISTS["Z6-I"]
    fl, fr = sp.diag(m.form[:24, :24], sp.zeros(6)), sp.diag(sp.zeros(24), -m.form[24:, 24:])
    amb = sp.Matrix([v + [0] * 6])
    co = amb * m.form * m.coords.T * m.gram.inv()
    assert (co * m.coords - amb).is_zero_matrix
    o = fa.Orbifold(6, m.coords * fl * m.coords.T, m.coords * fr * m.coords.T,
                    m.action_in_basis(1), list(co), [], ang, tw, name="Z6-I, left shift")
    o.base = o.I.basis * m.coords
    return o


def whole_key(x, q):
    return tuple(r22.whole(np.atleast_2d(q) @ x.keys)[0].tolist())


def compare(d, todo):
    lifts = {}
    for z in todo:
        t, i = map(int, z.split(":"))
        x = lifts.get(t) or r22.Lift(t)
        lifts = {t: x}
        t0, h = time.time(), r22.classes(d, t)[i]
        mine, roots = x.spectrum(h)
        orb = orbifold(x, h)
        gi = np.linalg.inv(np.array(orb.I.G.tolist(), float))
        back = gi @ np.array(orb.base.tolist(), float)[:, :24] @ x.proj22
        spec, out = {}, {}
        for a in range(6):
            spec[a] = orb.sector(a)
            for k in [k for k in orb.__dict__ if k == "_vec_cache"]:
                orb.__dict__[k].clear()
        bosons = fa.gauge_bosons(spec)
        vec = {a: (sum(n for (c, _), n in b.items() if any(c)),
                   sum(n for (c, _), n in b.items() if not any(c))) for a, b in bosons.items()}
        for name, ks in (("U", (0,)), ("T1", (1, 5)), ("T2", (2, 4)), ("T3", (3,))):
            ref, me = Counter(), Counter()
            for k in ks:
                for (ch, r, _), n in spec[k].items():
                    if r[0] == -fa.HALF and any(ch):
                        ref[whole_key(x, np.array([float(c) for c in ch]) @ back)] += n
            for q, n in zip(*mine[name], strict=True):
                if np.abs(q).max() > 1e-6:
                    me[whole_key(x, q)] += round(n)
            if name == "U":
                for q in roots:                                  # gauginos
                    me[whole_key(x, q)] += 1
            out[name] = (sum(ref.values()), sum(abs(ref[k] - me[k]) for k in {*ref, *me}))
        ferm = fa.weyl_fermions(spec)
        print(z, "N", fa.supersymmetries(orb, spec), "vectors by sector (charged, neutral)", vec,
              "index roots", len(roots), "| fermions, differences", out, "| tachyons",
              fa.tachyons(orb), "| Weyl fermions", sum(ferm.values()), round(time.time() - t0),
              "s", flush=True)


if __name__ == "__main__":
    compare(sys.argv[1], sys.argv[2:])
