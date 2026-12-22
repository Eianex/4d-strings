"""Flatness of the R6017 direction beyond any fixed degree (R6018).

W restricted to the fields that are on vanishes to all orders. With a = N_F/3 family fields and u
plane-2 singlets, H-momentum is saturated: exactly n - 3 picture changes are needed, a + u - 1 of
them in plane 2. The A2 heights (2/3 for theta^1 class 0, -1/3 for classes 1 and 2, 1 mod 3 for each
plane-2 step) then require N_0 + u = 1 mod 3, N_0 = number of family fields of class 0. Charge
neutrality forces N_0 + u = 0 mod 3 (`congruence`, checked on a basis of the integer kernel).
The sign (height = H-step mod 6 in plane 1, mod 3 in plane 2) is the one that makes the
supercurrent single-valued on the theta^1 state with H-momentum (-1/6, -1/3, -1/2).
`first` gives the lowest degree at which these rules allow a term with some fields off.

Same statement as a symmetry (`r_charges`): R = (A2 height) - (H-momentum in plane 2) is an integer
mod 3 on every field, W has R = 1, and a u(1)^12 rotation makes every field that is on neutral. The
direction keeps this Z3 R-symmetry. `r_one_masses`: rank of the mass matrix between the neutral
fields with R = 1 and those with R = 0. If it is maximal, the only F-terms left, those of the
R = 1 fields (degree >= 10), are absorbed by a small shift (implicit function theorem).
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_all_orders.py [--all-shifts]
"""

import itertools
import sys
from collections import Counter
from fractions import Fraction as Fr

import e6_aligned_vacuum as av
import e6_degree7 as d7
import e6_yukawa_vacuum as yv
import exotics as ex
import numpy as np
import sympy as sp
from scipy.optimize import Bounds, LinearConstraint, milp
from sympy.matrices.normalforms import smith_normal_decomp

from strings4d import e6_three_three_one as m


def a2_class(prog, f):
    return prog.classes[int(f.name[1])][int(f.name.split("_")[1])][0]


def heights(prog):
    """Three times the A2 height of theta^1 class 0, 1, 2."""
    return [int(3 * sum(v)) for v in m._a2_frame()["theta1"]]


def congruence(prog, on):
    """N_0 + u mod 3 on a basis of the integer solutions of charge neutrality (u(1)^12 only)."""
    fs = [prog.model.fs[prog.model.name[n]] for n, _ in on]
    fs = [f for f in fs if any(f.q)]
    w = sp.Matrix([f.qi for f in fs]).T
    d, _, v = smith_normal_decomp(w, domain=sp.ZZ)          # d = u w v
    rank = sum(1 for i in range(min(d.shape)) if d[i, i] != 0)
    kernel = v[:, rank:]
    assert (w * kernel).is_zero_matrix
    zero = [i for i, h in enumerate(heights(prog)) if h == 2]
    c = sp.Matrix([[int(f.tw == 1 and a2_class(prog, f) in zero) + int(f.name[:2] == "U2")
                    for f in fs]])
    return [int(x) % 3 for x in c * kernel], kernel.shape[1]


def first(prog, on, extra, start=3, cap=60, family=True):
    """Lowest degree >= start allowed by charge, family weight, point group, H-momentum and A2
    height for (fields on)^k times ``extra`` = [(field, component)]; None if none up to cap."""
    mo, hs = prog.model, heights(prog)
    fs = [(mo.fs[mo.name[n]], () if g is None else (g,)) for n, g in on]
    nv, nx = len(fs), len(fs) + 9                # exponents, twist, p+-, free pairs, A2 multiple
    rows, rhs = [], []
    cut = 14 if family else 12
    w = np.array([av.weight(f, k, mo.f)[:cut] for f, k in fs]).T
    we = np.sum([av.weight(f, k, mo.f)[:cut] for f, k in extra] + [[0.] * cut], axis=0)
    for r, b in zip(w, we, strict=True):
        rows.append([*r, *[0] * 9])
        rhs.append(-b)
    rows.append([*[f.tw for f, _ in fs], -6, *[0] * 8])
    rhs.append(-sum(f.tw for f, _ in extra))
    for i in range(3):
        q = [0] * 6
        q[2 * i], q[2 * i + 1] = -6, 6
        rows.append([*[float(6 * f.r[i]) for f, _ in fs], 0, *q, 0, 0])
        rhs.append(-6 - sum(float(6 * f.r[i]) for f, _ in extra))
    rows.append([*[1] * nv, 0, *[-1] * 6, -2, 0])
    rhs.append(3 - len(extra))

    def h(f):
        return hs[a2_class(prog, f)] if f.tw == 1 else 0

    rows.append([*[h(f) for f, _ in fs], 0, 0, 0, -3, 3, 0, 0, 0, -9])
    rhs.append(-sum(h(f) for f, _ in extra))
    lb, ub = np.zeros(nx), np.full(nx, 3. * cap)
    lb[-1] = -3 * cap
    size = LinearConstraint(np.r_[np.ones(nv), np.zeros(9)][None], start - len(extra),
                            cap - len(extra))
    s = milp(np.r_[np.ones(nv), np.zeros(9)], integrality=np.ones(nx), bounds=Bounds(lb, ub),
             constraints=[LinearConstraint(np.array(rows, float), rhs, rhs), size])
    return None if s.status == 2 else round(s.fun) + len(extra)


def field_r(prog, f):
    """R of a field before the gauge rotation, mod 3 (W has 1)."""
    h = Fr(heights(prog)[a2_class(prog, f)], 3) if f.tw == 1 else Fr(0)
    x = h - f.r[1]
    assert x.denominator == 1
    return int(x) % 3


def r_charges(prog, on):
    """{field: R mod 3} after the u(1)^12 rotation that makes every field of ``on`` neutral."""
    fs = [prog.model.fs[prog.model.name[n]] for n, _ in on]
    a = sp.Matrix([f.qi for f in fs])
    d, u, v = smith_normal_decomp(a, domain=sp.ZZ)          # d = u a v
    rank = sum(1 for i in range(min(d.shape)) if d[i, i] != 0)
    b = u * sp.Matrix([-field_r(prog, f) for f in fs])
    assert all(b[i] % 3 == 0 for i in range(rank, d.shape[0]))
    z = sp.zeros(d.shape[1], 1)
    for i in range(rank):
        z[i] = sp.Rational(b[i], d[i, i])
    x = v * z
    out = {f.name: (field_r(prog, f) + sum(p * q for p, q in zip(f.qi, x, strict=True))) % 3
           for f in prog.model.fs}
    assert all(out[f.name] == 0 for f in fs)
    return out


def mixed_anomalies(prog, r):
    """2 A mod 3 of Z3_R with colour and weak SU(3): gauginos 2, chiral fermions R - 2."""
    out = []
    for g in (prog.model.c, prog.model.w):
        a = 2 * 3 * 2
        for f in prog.model.fs:
            others = int(np.prod([abs(x) for j, x in enumerate(f.rep) if j != g]))
            a += {1: 0, 3: 1, 8: 6}[abs(f.rep[g])] * others * (r[f.name] - 2)
        out.append(a % 3)
    return out


def r_one_masses(prog, on, r, max_deg=6, seed=2):
    """Singular values of the mass matrix (neutral R = 1) x (all neutral), random coefficients."""
    mo, rng = prog.model, np.random.default_rng(seed)
    sq, _ = prog.exact(on)
    vev = prog.vevs(on, sq, rng)
    neutral = {x for k, v in prog.cats.items() if k != "W3" for x in v}
    ones = [n for n in sorted(neutral) if r[n] == 1]
    assert all(mo.fs[mo.name[n]].dim == 1 for n in ones)
    h = np.zeros((len(ones), mo.n))
    for n, off in itertools.product(range(3, max_deg + 1), (1, 2)):
        for c in d7.multisets(prog, vev, n, off):
            row = [s for s, i in enumerate(c) if mo.fs[i].name in ones]
            if len(row) != 1:
                continue
            for t in ex.contractions(mo.fs, c):
                cf, tens = rng.normal(), [vev.get(i) for i in t.slots]
                p = next(s for s, i in enumerate(t.slots) if mo.fs[i].name in ones)
                for q in range(n):
                    if q == p or any(i not in vev and s not in (p, q)
                                     for s, i in enumerate(t.slots)):
                        continue
                    v = ex.evaluate(t, tens, (p, q)).ravel()
                    b = int(mo.off[t.slots[q]])
                    h[ones.index(mo.fs[t.slots[p]].name), b:b + len(v)] += cf * v
    return ones, np.linalg.svd(h @ prog.neu.emb, compute_uv=False)


def analyse(key):
    prog = yv.Program(key)
    mo, on = prog.model, d7.r6017(prog)
    res, dim = congruence(prog, on)
    print("\n==", key, "N_0 + u mod 3 on a kernel basis of dimension", dim, ":", res)
    assert not any(res)
    r = r_charges(prog, on)
    print("  R (W has 1):", {k: sorted({str(r[n]) for n in v}) for k, v in
                            [*mo.kinds().items(), ("T", ["T3", "T1"]), ("Tb", ["Tb"])]})
    print("  2 A mod 3 with colour and weak SU(3):", mixed_anomalies(prog, r))
    ones, s = r_one_masses(prog, on, r)
    print("  neutral fields with R = 1:", ones, "mass rank to degree 6:", int((s > 1e-9).sum()))
    print("  terms with only fields on:", first(prog, on, [], cap=200, family=False))
    out = {}
    for a, i in enumerate(prog.neu.gen):
        f = mo.fs[i]
        col = prog.neu.emb[:, a][int(mo.off[i]):int(mo.off[i]) + f.dim].reshape(f.shape)
        k = tuple(int(x[0]) for x in np.nonzero(col)) if f.shape else ()
        if f.dim == 9 and (f.rep[mo.f] != 8 or k[0] == k[1]) or (f.name, k[0] if k else None) in on:
            continue
        out.setdefault(first(prog, on, [(f, k)]), set()).add(f.name)
    print("  first degree of an F-term on a field that is off:",
          {k: sorted(v) for k, v in out.items()}, flush=True)
    kinds = mo.kinds()
    udd = Counter(first(prog, on, [(mo.fs[mo.name[n]], ()) for n in (u, *p)])
                  for u in kinds["C_u"] for p in itertools.combinations(kinds["C_d"], 2))
    print("  u d d, first degree:", dict(udd), flush=True)
    lle = Counter(first(prog, on, [(mo.fs[mo.name[n]], ()) for n in (u, *p)])
                  for u in kinds["W_u"] for p in itertools.combinations(kinds["W_d"], 2))
    print("  charged-lepton Yukawas L H e, first degree:", dict(lle), flush=True)
    for lab, names in (("octets", kinds["A_c"]), ("charge one", None)):
        pairs = (itertools.combinations_with_replacement(names, 2) if names else
                 itertools.product(kinds["W_u"] + kinds["S+"], kinds["S-"]))
        c = Counter(first(prog, on, [(mo.fs[mo.name[n]], ()) for n in p]) for p in pairs)
        print("  mass terms,", lab, "first degree:", dict(c), flush=True)


def main(all_shifts=False):
    for key in (m.load() if all_shifts else [ex.CANON]):
        analyse(key)


if __name__ == "__main__":
    main("--all-shifts" in sys.argv)
