"""Second method for the reduction of the 6A classes with exchange to shifts (task sixa-exchange).

The exact modular engine is run twice for the same model: in the 6A frame (left rotation w of
frame shape 1^2 2^2 3^2 6^2, shift h in V_w, 6 Cartan charges) and in the shift frame (rotation nu,
shift H0 + h, 14 charges). The number of massless states of every sector and right-moving charge
has to agree. One shift per gauge algebra of each class. `twists` runs the shift frame with other
right twists and prints N, tachyons and the net content.
Needs the files named in e6_sixa_shifts.py.
Run: python FILE frames [names ...]   |   python FILE twists SHIFTS.json KIND [keys ...]
"""

import itertools
import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr

import e6_next_class as nc
import e6_sixa_shifts as sh
import e6_z6i_scan as s
import numpy as np
import sympy as sy

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d import niemeier_e6 as ne
from strings4d import z6ii_chirality as zc
from strings4d.front_b19 import GeneralGluedModel

C, HALF = sh.C, Fr(1, 2)
# name: (class of W(E6), oscillator angles or None for the stored ones, spin lift v or None)
KINDS = {"Z6-I": ("C3C6C6", "Z6-I", None), "Z6-II": ("A5xA1", "Z6-II", None),
         "Z3": ("3A2", (Fr(1, 3),) * 3, (0, Fr(1, 3), Fr(1, 3), Fr(-2, 3))),
         "Z6-I F": ("C3C6C6", "Z6-I", 1), "Z6-II F": ("A5xA1", "Z6-II", 1),
         "Z3 F": ("3A2", (Fr(1, 3),) * 3, (0, Fr(1, 3), Fr(1, 3), Fr(1, 3)))}


def coxeter(a, b):
    r, t = (np.eye(6) - np.outer(C @ x, x) for x in (a, b))
    return r @ t


def six_a_model(name):
    case, m, two, three = sh.CLASSES[name]
    one, w = np.eye(6), np.zeros((24, 24))
    mu, x, y = one, one, sh.zi.FLIP
    for n in "LR"[:m]:
        mu = mu @ coxeter(*sh.A2[n])
    for n in two:
        x = x @ coxeter(*sh.A2[n])
    for n in three:
        y = coxeter(*sh.A2["K" if n == "K" else "l"]) @ y
    w[:6, 6:12], w[6:12, :6], w[12:18, 12:18], w[18:, 18:] = mu, one, x, y
    w = sy.Matrix(np.round(w).astype(int).tolist())
    u, v, at = sy.zeros(1, 24), sy.zeros(1, 24), 12 if case == "A" else 18
    u[at + 1], v[at + 3] = 1, 1
    out = GeneralGluedModel(ne.niemeier_e6_basis(), ne.LEFT_FORM, w, u, v, C_SY,
                            ne.weyl_class("C3C6C6"))
    assert out.is_even_unimodular() and out.preserved()
    assert ne.cyclotomic_profile(w) == {1: 8, 2: 4, 3: 4, 6: 2}
    return out


C_SY = ne.E6_CARTAN


def fingerprint(spec):
    out = {}
    for k, st in spec.items():
        c = Counter()
        for (_, r, _), n in st.items():
            c[tuple(r)] += n
        out[k] = c
    return out


def algebra(lat, h):
    r = s.unbroken(lat, h)
    r = r[np.abs(r).max(1) > 1e-9]
    return " x ".join(f"{s.label(*t[:2])}_{t[2]}" for t in s.components(r))


def frames(names):
    six = np.array(list(itertools.product(range(6), repeat=6)))
    for name in names or sh.CLASSES:
        case, h0, _ = sh.setup(name)
        sp = s.space(case)
        lat, g = s.Lattice(sp, np.zeros(14, int)), np.round(sp.g).astype(int)
        c0, nb = sh.particular(name, sp)
        c = c0 + six @ nb
        c = c[np.einsum("ni,ij,nj->n", c, g, c) % 12 == 0]
        found = {}
        for x in c[np.random.default_rng(1).permutation(len(c))[:600]]:
            found.setdefault(algebra(lat, x @ sp.b / 6), x)
        m = six_a_model(name)
        b1, g1 = zc.invariant_basis(m, 1)
        b1, g1 = np.array(b1.tolist(), float)[:, :24], np.array(g1.tolist(), float)
        for group, x in found.items():
            t = time.time()
            h = (x - 6 * h0 @ sp.co) @ sp.b                     # 6 h, h in V_w
            a = h @ s.G24 @ b1.T @ np.linalg.inv(g1)
            assert np.abs(a - np.round(a)).max() < 1e-6 and np.abs(a @ b1 - h).max() < 1e-6
            one = f25.orbifold(m, [int(v) for v in np.round(a)], "Z6-I")
            s1 = fa.spectrum(one)
            amb = [sy.Rational(int(round(216 * v)), 216) for v in x @ sp.b / 6]
            two = nc.orbifold(nc.model(case), amb)
            s2 = fa.spectrum(two)
            print(name, group, "| same spectrum:", fingerprint(s1) == fingerprint(s2),
                  "| states by sector", [sum(st.values()) for st in s1.values()], "| N",
                  fa.supersymmetries(one, s1), fa.supersymmetries(two, s2), "| tachyons",
                  fa.tachyons(one), fa.tachyons(two), round(time.time() - t), "s", flush=True)


def register(kind):
    """Make a right twist of KINDS known to the engine wrappers."""
    cls, ang, v = KINDS[kind]
    nc.RIGHT[kind] = cls
    if isinstance(ang, str):
        ang, v0 = f25.TWISTS[ang]
        if v is not None:                                       # extra (-1)^F: one full turn
            v = (*v0[:-1], v0[-1] + 1)
        else:
            v = v0
    f25.TWISTS[kind] = nc.TWISTS[kind] = (ang, v)


def twisted(case, h, kind):
    """Exact-engine orbifold of the plain class with another right twist."""
    register(kind)
    return nc.orbifold(nc.model(case, kind), h, kind)


def twists(path, kind, *keys):
    data = json.load(open(path))
    for case in "AB":
        sp = s.space(case)
        lat = s.Lattice(sp, np.zeros(14, int))
        famb, _ = lat.f_vectors()
        used = {tuple(k[:2]) for v in data[case]["w"].values() for k in v}
        for row in data[case]["plain"]:
            key = tuple(row["key"])
            if key not in used or (keys and f"{case}{key[0]}" not in keys):
                continue
            t, x = time.time(), np.array(row["c"]) @ sp.b / 6
            o = twisted(case, [sy.Rational(int(round(216 * y)), 216) for y in x], kind)
            spec = fa.spectrum(o)
            rd = nc.Reading(o, spec)
            _, rs = nc.readings(rd, famb, x, s.G24)
            net = {str(sorted(k[1])) for k in rs}
            print(kind, case, key, algebra(lat, x), "| N", fa.supersymmetries(o, spec),
                  "| tachyons", fa.tachyons(o), "| anomaly free without Green-Schwarz",
                  f25.anomaly_free(spec), "| cubic", bool(nc.cubic(rd) > 1e-6), "| net fermions",
                  sum(rd.net.values()), "| readings", sorted(net), round(time.time() - t), "s",
                  flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "frames":
        frames(sys.argv[2:])
    else:
        twists(*sys.argv[2:])
