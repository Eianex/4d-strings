# ruff: noqa: E501
r"""The law of the charge sums and the Standard Model without a unified group (task origin-3).

t_n(z) = sum over net massless chiral fermions of (p.z)^n / n!, x = z^2/24 (left lattice norm, = sum of level x tr F^2).  With E2 = 1 - 24 q the coefficient of q^1 of
    M_n = sum_j (-E2 x)^j / j! t_(n - 2j)
must vanish when there is no cusp form of weight w = 13 - D/2 + n.  t_0 also has a q^0 term c: the net number of gravitini (only D = 6 and 10).
external(): massless spectra from other programs of the repository, D = 4 (SU(3)^7, T3, M1), D = 6 (K3 at a Z6 point: E7 x SU(2) x SU(9)), D = 8 (SU(9)^2, from the representations).
family(): the sums of one observed family; first non-zero degree 5.     Run: python FILE
"""

import gzip
import itertools
import json
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import sympy as sp
from origin2_weights import cusp, weight

DATA = Path(__file__).parents[1] / "data"


def su(n, r):
    """Weights of the antisymmetric tensor of rank r of SU(n), as rows."""
    out = []
    for c in itertools.combinations(range(n), r):
        w = np.full(n, -r / n)
        w[list(c)] += 1
        out.append(w)
    return np.array(out)


def tensor(*ws):
    out = np.zeros((1, 0))
    for w in ws:
        out = np.c_[np.repeat(out, len(w), 0), np.tile(w, (len(out), 1))]
    return out


def sums(p, m, z):
    y = p @ z.T
    f = 1.0
    t = {}
    for n in range(8):
        t[n] = (m[:, None] * y**n).sum(0) / f
        f *= n + 1
    return t


def su3_seven(z):
    d = json.loads((DATA / "su3_7_spectrum.json").read_text())
    rep = {(0, 0): np.zeros((1, 3)), (1, 0): su(3, 1), (0, 1): -su(3, 1)}
    a = np.array([[1, -1, 0], [0, 1, -1], [1, 0, -1]], float)
    rep[1, 1] = np.r_[a, -a, np.zeros((2, 3))]
    acc = 0
    lev = np.repeat(np.sqrt(np.array(d["levels"], float)), 3)
    for _, l, n in d["fields"]:
        p = tensor(*[rep[tuple(l[2 * i : 2 * i + 2])] for i in range(7)])
        s = sums(p, np.full(len(p), float(n)), z)
        acc = {k: s[k] + (acc[k] if acc else 0) for k in s}
    return acc, (z**2 * lev**2).sum(1)


def t3_model():
    t = json.loads(gzip.decompress((DATA / "t3_vacuum_table.json.gz").read_bytes()))
    p = np.array([[float(F(x)) for x in f["q"]] for f in t["fields"]])
    z = np.random.default_rng(1).normal(size=(6, p.shape[1])) / 3
    return sums(p, np.ones(len(p)), z), np.full(6, np.nan), len(p)


def m1_model():
    d = json.loads((DATA / "a2cubed_551D40AD725A_fields.json").read_text())
    g = np.array(d["gram"], float)
    p = np.array([f["charge"] for f in d["fields"]], float) / 432
    z = np.random.default_rng(1).normal(size=(6, len(p))) @ p / 20      # directions seen by the charges
    return sums(p @ g, np.ones(len(p)), z), np.einsum("ai,ij,aj->a", z, g, z), len(p)


def family():
    """Degree-n sums of one family of left-handed fermions Q, u^c, d^c, L, e^c on SU(3) x SU(2) x U(1): y normalised as measured."""
    a, b, w, y = sp.symbols("a b w y")
    c3, c2 = (a, b, -a - b), (w, -w)
    f = [(1, c3, c2, F(1, 6)), (-1, c3, (0,), F(-2, 3)), (-1, c3, (0,), F(1, 3)), (1, (0,), c2, F(-1, 2)), (1, (0,), (0,), F(1))]
    out = {}
    for n in range(1, 8):
        out[n] = sp.factor(sum((s * u + v + sp.Rational(q.numerator, q.denominator) * y) ** n for s, cu, cv, q in f for u in cu for v in cv))
    return out


def table():
    return {D: {n: (weight(D, n), cusp(weight(D, n))) for n in range(1, 8)} for D in (2, 4, 6, 8, 10, 12)}


def dims_with(order):
    """Even D from 2 to 24 where a set of net charges whose first non-zero sum has the given degree can exist."""
    return [D for D in range(2, 25, 2) if cusp(weight(D, order))]


def external():
    out = {}
    rng = np.random.default_rng(2)
    z = rng.normal(size=(6, 21)) / 2
    for i in range(0, 21, 3):
        z[:, i : i + 3] -= z[:, i : i + 3].mean(1, keepdims=True)
    t, z2 = su3_seven(z)
    out["D=4 SU(3)^7"] = {"t1": np.abs(t[1]).max(), "M3": np.abs(t[3] - z2 / 24 * t[1]).max(), "free t5": np.abs(t[5]).max()}
    t, _, n = t3_model()
    out["D=4 T3"] = {"fields": n, "t1": np.abs(t[1]).max(), "M3 (= t3)": np.abs(t[3]).max(), "free t5": np.abs(t[5]).max()}
    t, z2, n = m1_model()
    out["D=4 M1"] = {"fields": n, "t1": np.abs(t[1]).max(), "t3": np.abs(t[3]).max(), "M3": np.abs(t[3] - z2 / 24 * t[1]).max(), "free t5": np.abs(t[5]).max()}
    z = rng.normal(size=(6, 18)) / 2
    for i in (0, 9):
        z[:, i : i + 9] -= z[:, i : i + 9].mean(1, keepdims=True)
    one = np.zeros((1, 9))
    p = np.concatenate([tensor(su(9, 3), one), tensor(one, su(9, 3)), *[tensor(su(9, 1), su(9, 1))] * 3])
    for name, q in (("(9,9)", p), ("(9,9bar)", np.concatenate([p[:168], *[tensor(su(9, 1), -su(9, 1))] * 3]))):
        t = sums(q, np.ones(len(q)), z)
        z2 = (z**2).sum(1)
        out["D=8 SU(9)^2 with " + name] = {"t1": np.abs(t[1]).max(), "free t3": np.abs(t[3]).max(), "M5": np.abs(t[5] - z2 / 24 * t[3]).max()}
    return out


def k3():

    """D = 6: M4 at q^1 with c = -2 (one gravitino pair on the side of the gaugini): t4 - x t2 + 6 z^4 / 24 ... = t4 - x t2 + z^4 / 2 = 0, per direction of each E8."""
    from strings4d import k3_narain as k

    spec = k.spectrum_6d((F(1, 6), F(-1, 6)), k.SHIFT_A, k.SHIFT_B)
    p, m = [], []
    for st in spec.values():
        for kind, q, _l, mult in st:
            if kind in ("hyper", "vector"):
                p.append([float(x) for x in q])
                m.append(float(mult) * (1 if kind == "hyper" else -1))
    p, m = np.array(p), np.array(m)

    m = m / 2       # the list counts bosons: 4 per root and per hypermultiplet; gaugini and hyperini give 2
    z = np.random.default_rng(3).normal(size=(6, p.shape[1])) / 2
    t, z2 = sums(p, m, z), (z**2).sum(1)
    return {"H, V": k.counts_6d(spec), "factors": [f["name"] for f in k.gauge_factors(spec)], "odd sums": max(np.abs(t[n]).max() for n in (1, 3, 5)), "t4": np.abs(t[4]).max(), "M4": np.abs(t[4] - z2 / 24 * t[2] + z2**2 / 2).max()}


if __name__ == "__main__":
    for D, r in table().items():
        print("D =", D, "| degree: (weight, cusp forms)", r)
    for n, s in family().items():
        print("family, degree", n, ":", s)
    print("dimensions that admit net matter whose first non-zero sum has degree m:", {m: dims_with(m) for m in range(1, 10)})
    for name, r in external().items():
        print(name, {a: float(f"{b:.3g}") for a, b in r.items()})
    print("D=6 K3", k3())
