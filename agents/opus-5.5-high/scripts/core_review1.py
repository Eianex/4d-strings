# ruff: noqa: E501, E731, E741, B007, B905
r"""core-review1: independent check of the point A of core-fair1 on M1 (551D40AD725A)  (report core-review1.md, R13040 to R13059)

Nothing is imported from core_fair1.py nor from the programs it uses.  Raw files read (folder ../data):
a2cubed_551D40AD725A_fields.json (272 states: charges), chosen_551d_quartic.json (coefficients of W to four fields, 16 root generators), core_fair1.json (only the 37 state numbers and the values)

point  : D of the 22 charges and the 16 roots, F of ALL 272 states to four fields in 50 digits, W = 0?, gauge invariance of the table of W
forces : singular values of T x for the 38 generators, exact rank of the charges, the charge left, what each U(1) does to matter
Run: python core_review1.py point | forces        (seconds)
"""
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from math import factorial
from pathlib import Path

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parents[1] / "data"
FIELDS = json.loads((HERE / "a2cubed_551D40AD725A_fields.json").read_text())
Q4 = json.loads((HERE / "chosen_551d_quartic.json").read_text())
FL = FIELDS["fields"]
Q = np.array([f["charge"] for f in FL], dtype=np.int64)
GRAM = np.rint(np.array(FIELDS["gram"])).astype(np.int64)
SM = np.array(FIELDS["sm roots a, b, w"], dtype=np.int64)
YF = np.array([Fraction(x).limit_denominator(6) for x in FIELDS["6Y functional (6 q gram y / 432)"]])
GST = 1.12
TERMS = [(tuple(t), c, 3) for t, c in Q4["C3"]] + [(tuple(t), c, 4) for t, c in Q4["lambda"]]
Y6 = [sum(6 * int(a) * b for a, b in zip(q, GRAM @ YF, strict=True)) / 432 for q in Q]
DYN = np.array([[int(2 * (q @ GRAM @ s) // (s @ GRAM @ s)) for s in SM] for q in Q])


def values():
    z = json.loads((HERE / "core_fair1.json").read_text())["A"]
    mp.mp.dps = 50
    return z["raw"], [mp.exp(mp.mpc(a, b)) for a, b in z["log values"]]


def rank(rows):
    """exact rank and null space test over the rationals (fractions)"""
    m, r = [[Fraction(int(x)) for x in v] for v in rows], 0
    for c in range(len(m[0]) if m else 0):
        p = next((i for i in range(r, len(m)) if m[i][c]), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        m[r] = [x / m[r][c] for x in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c]:
                m[i] = [a - m[i][c] * b for a, b in zip(m[i], m[r], strict=True)]
        r += 1
    return r


def gradient(x):
    """F_i for every state and W; x: dict state -> value; returns F, sum of moduli, number of products"""
    f, a, n, w, wa = defaultdict(lambda: mp.mpc(0)), defaultdict(lambda: mp.mpf(0)), Counter(), mp.mpc(0), mp.mpf(0)
    for t, c, d in TERMS:
        k = mp.mpf(c) * (mp.mpf(GST) if d == 4 else 1) / mp.mpf(int(np.prod([factorial(v) for v in Counter(t).values()])))
        if abs(c) < 1e-6:
            continue
        for i in set(t):
            rest = list(t)
            rest.remove(i)
            if all(j in x for j in rest):
                z = k * t.count(i) * mp.fprod(x[j] for j in rest)
                f[i] += z
                a[i] += abs(z)
                n[i] += 1
        if all(j in x for j in t):
            z = k * mp.fprod(x[j] for j in t)
            w, wa = w + z, wa + abs(z)
    return f, a, n, w, wa


def point():
    raw, v = values()
    x = dict(zip(raw, v, strict=True))
    tr = Q.sum(0)
    d = [mp.fsum(int(Q[j, k]) * abs(z)**2 for j, z in x.items()) / 432 + mp.mpf(int(tr[k])) / 432 / (48 * mp.pi**2) for k in range(22)]
    o = [mp.fsum(mp.mpf(e[2]) * mp.conj(x[e[0]]) * x[e[1]] for e in g if e[0] in x and e[1] in x) for _, g in Q4["generators"]]
    kept = sum(any(e[0] in x and e[1] in x for e in g) for _, g in Q4["generators"])
    print("states on", len(x), "| largest |D| of 22 charges", mp.nstr(max(map(abs, d)), 3), "| of 16 roots", mp.nstr(max(map(abs, o)), 3), "with products in", kept, "of them")
    print("sum of all charges", [int(t) for t in tr], "| FI term, largest", mp.nstr(max(abs(int(t)) for t in tr) / (432 * 48 * mp.pi**2), 3))
    f, a, n, w, wa = gradient(x)
    print("equations F with some product, over all 272 states:", len(f), "| products", dict(sorted(n.items())), "| equations of states that are ON", sorted(set(f) & set(x)))
    print("largest |F|", mp.nstr(max(map(abs, f.values())), 3), "| largest |F| / sum of moduli", mp.nstr(max(abs(f[i]) / a[i] for i in f), 3), "| smallest sum of moduli", mp.nstr(min(a.values()), 3))
    print("V = sum |F|^2 + |D|^2", mp.nstr(mp.fsum(abs(z)**2 for z in [*f.values(), *d, *o]), 3), "| W to four fields: products with every state on", mp.nstr(wa, 3))
    rng, y = np.random.default_rng(1), {}
    for i in range(272):
        y[i] = mp.mpc(*rng.normal(size=2))
    for deg in (3, 4):                                        # the table must be invariant order by order under each generator, at a random point of all 272 states
        keep = [t for t in TERMS if t[2] == deg]
        old, TERMS[:] = list(TERMS), keep
        g, m, *_ = gradient(y)
        TERMS[:] = old
        s = []
        for _, gen in Q4["generators"]:
            z = [g[e[0]] * mp.mpf(e[2]) * y[e[1]] for e in gen]
            s.append(abs(mp.fsum(z)) / mp.fsum(map(abs, z)))
        print("W of", deg, "fields: change under the 16 roots / size", mp.nstr(max(s), 3), "| terms whose charges do not add to zero", sum(any(Q[list(t)].sum(0)) for t, *_ in keep))


def moved(x, imag=False):
    """T x for the 22 charges and the 16 roots (each root and its opposite are both in the list)"""
    z = np.zeros(272, complex)
    for i, v in x.items():
        z[i] = complex(v)
    out = [Q[:, k] / 432 * z for k in range(22)]
    for _, g in Q4["generators"]:
        v = np.zeros(272, complex)
        for e in g:
            v[e[0]] += e[2] * z[e[1]]
        out.append(v)
    return np.array(out)


def forces():
    raw, v = values()
    M = moved(dict(zip(raw, v, strict=True)))
    sv = np.linalg.svd(M, compute_uv=False)
    alg = 22 - (22 - rank(np.unique(Q, axis=0))) + 16
    r = np.linalg.matrix_rank
    print("generators of the gauge group:", rank(np.unique(Q, axis=0)), "charges + 16 roots =", alg)
    print("singular values of T x:", " ".join(f"{s:.2e}" for s in sv))
    sv = np.maximum(sv, 1e-20)
    k = int(np.argmax(sv[:-1] / sv[1:]))
    print("largest gap after", k + 1, f"ratio {sv[k] / sv[k + 1]:.1e}", "| forces left", alg - (k + 1))
    # real version: Hermitian generators acting on real and imaginary parts -> Gram matrix of vector masses
    X = np.concatenate([M[:22], *[np.array([M[22 + i] + M[22 + j], 1j * (M[22 + i] - M[22 + j])]) for i, (a, _) in enumerate(Q4["generators"]) for j, (b, _) in enumerate(Q4["generators"]) if i < j and (np.array(a) == -np.array(b)).all()]])
    m2 = (X.conj() @ X.T).real
    e = np.sort(np.linalg.eigvalsh(m2))[::-1]
    print("vector masses squared (all 38 real generators, arbitrary normalisation):", " ".join(f"{s:.1e}" for s in e))
    on = Q[raw]
    ron = rank(on)
    print("exact rank of the charges of the 37 states on:", ron)
    mat = [i for i in range(272) if DYN[i].any() or Y6[i] != 0]
    print("rank with the SM-charged states added", rank(np.r_[on, np.unique(Q[mat], axis=0)]), "| colour 2 + weak 1 + hypercharge 1 = 4 expected above the vacuum")
    # every charge that vanishes on the vacuum, modulo colour and weak isospin, must be hypercharge: exact comparison of kernels
    y6 = np.array(Y6)
    print("6Y on the 37 states", set(map(str, y6[raw])), "| 6Y takes the values", sorted({int(y) for y in y6}), "whole:", all(y.denominator == 1 for y in y6))
    p6 = 6 * Q - 2 * np.outer(2 * DYN[:, 0] + DYN[:, 1], SM[0]) - 2 * np.outer(DYN[:, 0] + 2 * DYN[:, 1], SM[1]) - 3 * np.outer(DYN[:, 2], SM[2])
    base = rank(p6[raw])
    e = next(i for i in mat if not DYN[i].any() and y6[i] == 6)
    print("projected charges: rank on", base, "| with one e added", rank(np.r_[p6[raw], p6[[e]]]), "| with all matter", rank(np.r_[p6[raw], np.unique(p6[mat], axis=0)]), "=> charges on matter besides 6Y:", rank(np.r_[p6[raw], np.unique(p6[mat], axis=0)]) - base - 1)
    tri = (DYN[:, 0] + 2 * DYN[:, 1]) % 3
    dub = DYN[:, 2] % 2
    print("electric charge, whole for every colour singlet combination:", Counter(str((Fraction(int(y), 6) + Fraction(int(d), 2) - Fraction(2 * int(t), 3)) % 1) for y, t, d in zip(y6, tri, dub, strict=True)), Counter(str((Fraction(int(y), 6) + Fraction(int(d), 2) - Fraction(int(t), 3)) % 1) for y, t, d in zip(y6, tri, dub, strict=True)))
    for name, x in (("without the 8 hidden root pairs", 22),):
        print("only charges", name, "rank of T x", int(r(M[:x], tol=1e-9 * sv[0])))


if __name__ == "__main__":
    {"point": point, "forces": forces}[sys.argv[1]](*sys.argv[2:])
