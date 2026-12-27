# ruff: noqa: E501, E741
"""Quadruple precision for the vacua of t3_point_exact.py (task t3-point-a): V = sum |F|^2 + sum D^2 / 2 with ALL hidden generators and all the terms kept there.

The invariants get rational coefficients (row reduction of the null space of the root generators), so the gauge identities among the F are exact.  Double-precision
solution of the same equations, then Newton with 60-digit residuals and a double-precision derivative (shortest correction).
fine(base, S, z) -> (point, report).   Run: python FILE TABLE OUT_OF_EXACT.json SET_NUMBER RESULT.json NAME
"""

import json
import sys
from collections import defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import mpmath as mp
import numpy as np
from t2_vacuum import Model
from t2_vacuum_point import algebra
from t3_point_exact import GOLD, Base, Equations


def rational(t):
    """Same invariants, reduced row echelon basis for every set of monomials; coefficients become fractions of small denominator."""
    g = defaultdict(list)
    for tail, d, u, c in t.I:
        g[tail, d].append({tuple(r): x for r, x in zip(u.tolist(), c, strict=True)})
    out = []
    for (tail, d), l in g.items():
        mono = sorted({u for r in l for u in r})
        a, p = np.array([[r.get(u, 0.0) for u in mono] for r in l]), 0
        for c in range(len(mono)):
            if p == len(a):
                break
            k = p + int(np.argmax(np.abs(a[p:, c])))
            if abs(a[k, c]) < 1e-7:
                continue
            a[[p, k]] = a[[k, p]]
            a[p] /= a[p, c]
            for i in range(len(a)):
                if i != p:
                    a[i] -= a[i, c] * a[p]
            p += 1
        assert p == len(a), "dependent invariants"
        for r in a:
            f = [Fr(float(x)).limit_denominator(60) if abs(x) > 1e-7 else Fr(0) for x in r]
            assert max(abs(float(x) - y) for x, y in zip(f, r, strict=True)) < 1e-7
            k = [i for i, x in enumerate(f) if x]
            out.append((tail, d, np.array([mono[i] for i in k]), [f[i] for i in k]))
    out.sort(key=lambda x: (x[1], x[2].tolist()))
    return out


def fine(base, S, z, digits=60, steps=40, scaled=False):
    # scaled: every row of the Newton system divided by its size, for conditions of very different degree
    m, S = base.m, sorted(S)
    frac = rational(base.t)
    base.t.I[:] = [(a, d, u, np.array([float(x) for x in c])) for a, d, u, c in frac]
    e = Equations(base, S, m.generates_w(S)[1])
    v = float(np.abs(z).max())
    z, err = e.solve(z, np.vdot(z, z).real, 1 / min(v, 1) ** 2)
    st, _, _ = e.state(z)
    mp.mp.dps = digits
    num = {}
    # the phase of a product is exp(2 pi i n GOLD) with n its position in the sorted list, products without any term on S included: recover n from the number itself
    for a, r, k in e.list:
        c = tuple(sorted((a, *r)))
        if c not in num:
            n = next(n for n in range(1, 200000) if abs(np.exp(2j * np.pi * (n * GOLD % 1)) - k) < 1e-12)
            num[c] = mp.expjpi(2 * n * mp.mpf(GOLD))
    loc, row = {int(x): i for i, x in enumerate(e.p)}, {x: a for a, x in enumerate(e.xs)}
    use = {b for a, r, _ in e.list for b in (a, *r)}
    ins, outs = {}, {}
    for a in use:
        _, _, u, c = frac[a]
        ins[a], outs[a] = [], []
        for r, x in zip(u.tolist(), c, strict=True):
            o = [i for i in r if i not in loc]
            x = mp.mpf(x.numerator) / x.denominator
            if not o:
                ins[a].append(([loc[i] for i in r], x))
            elif len(o) == 1 and o[0] in row:
                outs[a].append((row[o[0]], [loc[i] for i in r if i in loc], x))
    ne = list(m.ne)
    pos = {i: a for a, i in enumerate(S)}
    roots = []
    for g in algebra(m, ne)[1].values():
        l = [(pos[ne[i]], pos[ne[j]], int(round(g[i, j]))) for i, j in zip(*np.nonzero(g), strict=True) if ne[i] in pos and ne[j] in pos]
        roots += [l] if l else []
    q = [[mp.mpf(x) / 6 for x in m.v[i][:22]] for i in S]
    qf = np.array(q, float)

    def res(z):
        d = [mp.fsum(q[a][k] * abs(z[a]) ** 2 for a in range(len(S))) for k in range(22)] + [mp.fsum(c * mp.conj(z[i]) * z[j] for i, j, c in l) for l in roots]
        val = {a: mp.fsum(c * mp.fprod(z[i] for i in u) for u, c in ins[a]) for a in use}
        coef = defaultdict(lambda: mp.mpc(0))
        for a, r, _ in e.list:
            coef[a] += num[tuple(sorted((a, *r)))] * mp.fprod(val[b] for b in r)
        f = [mp.mpc(0)] * len(e.xs)
        for a, k in coef.items():
            for x, u, c in outs[a]:
                f[x] += k * c * mp.fprod(z[i] for i in u)
        return d, f

    zz = [mp.mpc(complex(x)) for x in z]
    for _ in range(steps):
        d, f = res(zz)
        size = mp.fsum(abs(x) ** 2 for x in f) + mp.fsum(abs(x) ** 2 for x in d) / 2
        if size < mp.mpf(10) ** -90:
            break
        x = np.array([complex(a) for a in zz])
        rows, rhs = [np.c_[2 * (qf.T * x.real), 2 * (qf.T * x.imag)]], [mp.re(a) for a in d[:22]]
        for l, t in zip(roots, d[22:], strict=True):
            a, b = np.zeros(len(S), complex), np.zeros(len(S), complex)  # d(conj(z_i) z_j c) = a dz + b dconj(z)
            for i, j, c in l:
                a[j] += c * np.conj(x[i])
                b[i] += c * x[j]
            y = np.r_[a + b, 1j * (a - b)]
            rows += [y.real[None], y.imag[None]]
            rhs += [mp.re(t), mp.im(t)]
        j = e.F(x)[1]
        rows += [np.c_[j.real, -j.imag], np.c_[j.imag, j.real]]
        rhs += [mp.re(a) for a in f] + [mp.im(a) for a in f]
        big = max(abs(a) for a in rhs)
        rows, rhs = np.concatenate(rows), np.array([float(a / big) for a in rhs])
        if scaled:
            k = np.linalg.norm(rows, axis=1)
            k[k < 1e-40] = 1
            rows, rhs = rows / k[:, None], rhs / k
        s = np.linalg.lstsq(rows, rhs, rcond=1e-11 if scaled else 1e-15)[0]
        zz = [a - big * mp.mpc(s[i], s[i + len(S)]) for i, a in enumerate(zz)]
    return dict(zip(S, zz, strict=True)), {"V": mp.nstr(size, 3), "largest D": mp.nstr(max(abs(a) for a in d), 3), "largest F": mp.nstr(max([abs(a) for a in f] or [0]), 3), "terms": len(e.list), "invariants": len(frac), "state": st, "double": err}


if __name__ == "__main__":
    mo = Model(sys.argv[1])
    r = next(r for r in json.loads(Path(sys.argv[2]).read_text()) if r["set"] == int(sys.argv[3]))
    ba = Base(mo)
    for mono, c in r.get("extra", []):
        ba.t.add([tuple(u) for u in mono], np.array(c))
    z0 = {int(i): complex(float(a), float(b)) for i, (a, b) in r["point"].items()}
    big = max(abs(x) for x in z0.values())
    S0 = sorted(i for i, x in z0.items() if abs(x) > 1e-5 * big)  # fields that fade away are at zero: the smaller support has its own sources
    p, rep = fine(ba, S0, np.array([z0[i] for i in S0]))
    print(sys.argv[5], len(S0), "fields", rep)
    f0 = Path(sys.argv[4])
    old = json.loads(f0.read_text()) if f0.exists() else {}
    old[sys.argv[5]] = {str(i): [mp.nstr(x.real, 55), mp.nstr(x.imag, 55)] for i, x in p.items()}
    f0.write_text(json.dumps(old))
