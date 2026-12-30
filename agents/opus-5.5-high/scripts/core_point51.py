# ruff: noqa: E501, E741
r"""core-point51: is the stored point P of M51 our first point with every known exit to more dimensions closed?  (report core-point51.md, R12560 to R12579)

hand  : the norm argument for one trio (level 2), and for the two six-field terms: sectors, right class, currents of each plane
zeros : every term of W of the neutral fields with four and six fields sorted by (sectors, one right class or more, currents of the single plane); which are exactly zero; pieces before and after they cancel
frame : the terms that could hold P in three other choices of the picture change, for all copies; size of a six-field term that is not zero, in two orders (control)
long  : terms of seven and eight fields (first argument) that hold 229 or 235 when at most one more field is off
points: generators really left at P and at other solutions: P | cubic | four | route229 | route235, and the ways to switch on one of the four fields that can break the extra force: way1 | way1up | way2 | way3
walk  : from P, the whole trio (229, 237, 263) or (232, 235, 259) made larger in steps, D = 0 of the whole group and F = 0 with every term to six fields that is not zero
Run: PYTHONPATH=../../../src:. python core_point51.py hand | zeros | frame | long 7 | long 8 | walk 229 | walk 235 | points P        (each under a minute, frame a little more)
"""
import itertools
import json
import sys
import warnings
from collections import Counter
from functools import lru_cache
from pathlib import Path

import numpy as np

HOLD = ((1, 25, 44, 229, 231, 232), (1, 32, 37, 229, 231, 232), (5, 27, 40, 231, 235, 237), (5, 28, 39, 231, 235, 237), (13, 28, 42, 231, 235, 237), (13, 30, 40, 231, 235, 237))
TRIO = {229: (229, 237, 263), 235: (232, 235, 259)}


@lru_cache(None)
def start():
    """model, tree amplitudes, stored point P, its fields that are off and on"""
    from core_m51_model import Model
    from core_ratio56 import Tree
    m = Model()
    m.M.K = m.M.a
    P = json.loads((Path(__file__).resolve().parents[1] / "data" / "core_m51_point.json").read_text())["P"]
    return m, Tree(m.Q), P, set(P["off"]), [i for i in m.zero if i not in P["off"]]


def kind(t):
    m = start()[0]
    tw = [i for i in t if m.M.a[i]]
    one = len({tuple(np.round(6 * m.M.k[i]).astype(int)) for i in tw}) == 1
    return tuple(sorted(int(m.M.a[i]) for i in tw)), "one class" if one else "several", tuple(np.round(m.M.h[list(t)].sum(0) - 1).astype(int).tolist())


def vanishes(t, tries=6, seed=0):
    """exact: some order of the fields in which every piece cancels"""
    T, r = start()[1], np.random.default_rng(seed)
    return any(not T.pieces([t[i] for i in r.permutation(len(t))]) for _ in range(tries))


def raw(t):
    """closed pieces of the term before equal integrals are added: {integral: list of weights}"""
    T = start()[1]
    q, n, out = T.q, len(t), {}
    opt = [T.zero_picture(i) for i in t[3:]]
    for c in itertools.product(*opt):
        V = [q.fp[t[0]], q.fm[t[1]], q.b1[t[2]], *[x[0] for x in c]]
        if np.abs(sum(V)[:-1]).max() > 1e-6:
            continue
        w, K = np.prod([x[1] for x in c]), [q.co(x)[0] for x in V]
        s = K[0]
        for k in K[1:]:
            w, s = w * q.eps(s, k), s + k
        key = tuple(round(12 * float(V[i][q.np:] * q.d[q.np:] @ V[j][q.np:])) for i, j in itertools.combinations(range(n), 2))
        out.setdefault(key, []).append(complex(np.round(w, 6)))
    return out


def hand():
    v = {a * a - a * b + b * b for a in range(-12, 13) for b in range(-12, 13)} - {0}
    print("a^2 - a b + b^2 = 2 (c^2 - c d + d^2), a and b to 12: common values", sorted(v & {2 * x for x in v}), "| with two trios, 1 + 1 = 2 x 1:", 1 + 1 == 2)
    m, _, P, off, _ = start()
    for t in HOLD:
        s, one, n = kind(t)
        print(t, "sectors of the twisted fields", s, one, "| currents in the planes (1/6, 1/6, 1/3)", n, "| off at P", sorted(off & set(t)), "| allowed by the copies", m.by_copies(t))


def zeros():
    m, *_ = start()
    D = Counter()
    keep = []
    for n in (4, 5, 6):
        for t in m.products(m.zero, n):
            s, one, c = kind(t)
            z = vanishes(t)
            D[n, s, one, "currents of the single plane " + ("odd" if c[2] % 2 else "even"), "zero" if z else "not zero"] += 1
            if n == 6 and not z:
                keep.append(t)
    print(*sorted(D.items()), sep="\n")
    print("six fields, not zero:", keep)
    for t in HOLD:
        for o in (t, (t[3], t[4], t[0], t[1], t[2], t[5]), (t[5], t[1], t[3], t[4], t[2], t[0])):
            print(o, "closed pieces: weights with the same integral", list(raw(o).values()))


def frame():
    from core_ratio56 import Tree
    from m30_quartic import Quartic
    m, T, *_ = start()
    for seed in (0, 3, 7):
        U = Tree(Quartic(m.Q.s, seed))
        for t in HOLD[:1] + HOLD[2:3]:
            n = [sum(abs(w) for w in U.pieces(f).values()) for f in itertools.product(*[m.copy[i] for i in t])]
            print("frame", seed, t, "sum of |weights| for each choice of the copies", np.round(n, 9).tolist())
    c = (27, 40, 54, 89, 235, 237)
    r = np.random.default_rng(1)
    o = sorted((-min(T.margin(*k) for k in p), g) for g in ([c[i] for i in r.permutation(6)] for _ in range(60)) if (p := T.pieces(g)))
    for g in (o[0][1], next(g for _, g in o if {*g[:2]} != {*o[0][1][:2]})):
        print("control, not zero:", g, "|mu6| = {:.2f} +- {:.2f}".format(*T.mu(g, 1500000)))


def long(n):
    m, _, _, off, on = start()
    n = int(n)
    for f in TRIO:
        s = {tuple(sorted((*e, *t))) for e in [(f,), *[(f, x) for x in off]] for t in m.products([*on, f], n - len(e), e)}
        r = [t for t in sorted(s) if not vanishes(t, 4)]
        print(n, "fields with", f, "and at most one more field off: allowed", len(s), "| not found zero", len(r), "| fields off with it", dict(Counter(tuple(sorted(off & set(t) - {f})) for t in r)), r[:8], flush=True)


def generators(z):
    """matrices (fields x fields) of the 22 charges and of the 80 or so roots; singular values and combinations that leave z in place"""
    m = start()[0]
    n = len(z)
    T = [np.diag(q).astype(complex) for q in np.linalg.svd(m.M.P, full_matrices=False)[2][:22] @ m.M.P.T]
    for mv in m.Z.move:
        t = np.zeros((n, n), complex)
        for i, j, s in mv.tolist():
            t[j, i] += s
        T.append(t)
    U, s, _ = np.linalg.svd(np.array([t @ z for t in T]), full_matrices=False)
    return T, U, s


def extra(z, tag, show=False):
    """the generators that act on z with less than 1e-5: how many beyond our twelve, and the charges of the extra one"""
    m = start()[0]
    T, U, s = generators(z)
    k = int((s > 1e-5).sum())
    print(f"{tag} | generators {len(s)}, unbroken {len(s) - k}, singular values around the gap", [f"{x:.0e}" for x in s[k - 2:k + 3]])
    if not show or len(s) - k == 12:
        return
    S = [np.tensordot(U[:, a].conj(), np.array(T), 1) for a in range(k, len(s))]
    # the extra one commutes with colour and weak force: it is the part of the unbroken algebra that is a number on each of our multiplets and is not hypercharge
    n = len(z)
    A = np.array([x.ravel() for x in S])
    com = np.array([np.concatenate([(x @ y - y @ x).ravel() for y in S]) for x in S])
    u, r, _ = np.linalg.svd(com, full_matrices=False)
    C = u[:, r < 1e-4].conj().T @ A                                                         # centre: hypercharge and the extra force
    print("   centre of the unbroken algebra:", len(C), "charges;", "size of the rest", round(float(r[r > 1e-4].min()), 3), "of", len(s) - k)
    C = C.reshape(-1, n, n)
    names = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, 1), "d": (0, 1, 0, 0), "L or H_d": (0, 0, 1, 0), "e": (0, 0, 0, -1), "N": (0, 0, 0, 0)}
    # basis free: joint eigenvalues of the two commuting charges on each kind of field, then add hypercharge until Q and u agree
    val = {}
    for nm, l in names.items():
        for sg in (1, -1):
            ix = [i for i, x in enumerate(m.lab) if x == tuple(sg * v for v in l)]
            B = [c[np.ix_(ix, ix)] for c in C]
            w = sum(x * y for x, y in zip((.731, .417 + .3j), B, strict=False))
            _, V = np.linalg.eig(w)
            Vi = np.linalg.inv(V)
            val[nm, sg] = np.array([[(Vi @ x @ V)[i, i] for i in range(len(ix))] for x in B]).T
    # hypercharge is zero on every neutral field: the combination with the largest action there is the extra force
    _, _, vh = np.linalg.svd(val["N", 1])
    x = {q: a @ vh[0].conj() for q, a in val.items()}
    qx, ux = x["Q", 1][0], x["u", 1][0]
    y0 = {q: a @ vh[1].conj() for q, a in val.items()}
    t = -(qx - ux) / (y0["Q", 1][0] - y0["u", 1][0]) if abs(y0["Q", 1][0] - y0["u", 1][0]) > 1e-9 else 0     # add hypercharge until Q and u have the same charge
    f = {q: x[q] + t * y0[q] for q in x}
    c = -1 / f["Q", 1][0]
    for q in f:
        w = f[q] * c
        assert np.abs(w.imag).max() < 1e-3
        if q == ("N", -1):
            continue
        print("   ", q[0], "mirror" if q[1] < 0 else "", dict(sorted(Counter(np.round(w.real, 2).tolist()).items())))


def points(which="P", seeds="3"):
    """P and other solutions of the same equations: how many generators are really left; which neutral fields feel the extra force"""
    from core_m51_vacuum import Flat
    m, _, P, off, _ = start()
    z = np.zeros(len(m.lab), complex)
    for i, x in P["values"].items():
        z[int(i)] = complex(*x)
    if which == "P":
        extra(z, "stored P", True)
        T, U, s = generators(z)
        k = int((s > 1e-5).sum())
        A = np.array([np.tensordot(U[:, a].conj(), np.array(T), 1) for a in range(k, len(s))])[:, m.zero][:, :, m.zero]
        w = (np.abs(A)**2).sum((0, 2))
        S = generators(z)[0]
        x = [i for i, y in zip(m.zero, w, strict=True) if y > 1e-9]
        pairs = sorted({(i, j) for t in S[22:] for i in x for j in x if i < j and abs(t[i, j]) + abs(t[j, i]) > .5})
        print("   joined in doublets by a hidden root:", pairs, "| alone:", [i for i in x if not any(i in p for p in pairs)])
        sign = {5: -.5, 13: -.5, 27: .5, 30: .5, 39: .5, 42: .5, 51: .5, 54: .5, 127: .5, 128: .5, 100: 1, 112: 1, 324: 1, 344: 1, 89: -1, 200: -1, 216: -1, 355: -1}
        eq = [(m.M.P[i], 0) for i in m.zero if i not in x] + [(m.M.P[i] + m.M.P[j], 2 * sign[i]) for i, j in pairs] + [(m.M.P[i], sign[i]) for i in x if not any(i in p for p in pairs)]
        A0, b0 = np.array([e[0] for e in eq]), np.array([float(e[1]) for e in eq])
        q = np.linalg.lstsq(A0, b0, rcond=None)[0]
        print("   abelian charge c: 0 on the other", len(m.zero) - len(x), "neutral fields, 1/2 on the doublets (minus on 5, 13), +1 on 100, 112, 324, 344, -1 on 89, 200, 216, 355: error", f"{np.abs(A0 @ q - b0).max():.0e}", "| sum over all fields (anomalous part)", round(float(m.M.P.sum(0) @ q), 6))
        print("   neutral fields that feel it:", {i: "off" if i in off else round(float(abs(z[i])), 3) for i, x in zip(m.zero, w, strict=True) if x > 1e-9})
        return
    W3 = {tuple(t): float(s) for t, s in zip(m.Z.cu.tolist(), m.Z.sign, strict=True) if set(t) <= set(m.zero)}
    W4 = W3 | {t: .03 * m.four(t) for t in m.products(m.zero, 4)}
    four = [229, 52, 200, 216, 355, 344, 89, 100, 112, 324]
    B = [89, 200, 216, 355]                                                                 # the only fields that can break the extra force
    sets = {"cubic": (W3, [229, 52], []), "four": (W4, four, []), "route229": (W4, [x for x in off if x != 229] + [232], [[229], [237], [263]]), "route235": (W4, [x for x in off if x != 235] + [237], [[232], [235], [259]]),
            "way1": (W4, [355, 200, 216, 185], [[89]]), "way1up": (W4, [355, 200, 216, 185, 229, 52], [[89]]), "way2": (W4, [355, 231], [B]), "way3": (W4, [1], [B])}
    W, o, need = sets[which]
    for seed in range(int(seeds)):
        z, V = Flat(m, o, W, need=need).solve(tries=1, seed=seed)
        extra(z, f"{which}, seed {seed}, violation {V:.0e}, |v| of 89, 200, 216, 355: {np.round(np.abs(z[B]), 3).tolist()}, sum |v|^2 {(np.abs(z)**2).sum():.0f}")
        sys.stdout.flush()


def walk(f, steps="0 1 4 16 32 64 128"):
    """|v|^2 of the three fields of the trio = value at P + step; the rest is solved again"""
    from core_m51_vacuum import Flat
    from scipy.optimize import least_squares
    m, _, P, off, _ = start()
    f = int(f)
    W = {tuple(t): float(s) for t, s in zip(m.Z.cu.tolist(), m.Z.sign, strict=True) if set(t) <= set(m.zero)} | {t: .03 * m.four(t) for t in m.products(m.zero, 4)}
    W |= {t: 1e-3 for t in m.products(m.zero, 6) if not vanishes(t)}                     # sizes of the six-field terms: put by hand
    z = np.zeros(len(m.lab), complex)
    for i, x in P["values"].items():
        z[int(i)] = complex(*x)
    F = Flat(m, off - {f}, W)
    at, z0 = [m.zero.index(i) for i in TRIO[f]], z.copy()
    w = F.b.T @ z[m.zero]
    x, r = np.r_[w.real, w.imag], len(w)
    print("terms of F used", len(W), "| at P: residue", f"{np.abs(F.res(x)).max():.0e}", "| trio", {i: round(float(abs(z0[i])**2), 3) for i in TRIO[f]})
    for s in map(float, steps.split()):
        want = np.array([abs(z0[i])**2 + s for i in TRIO[f]])
        B = F.b[at]

        def res(x, want=want, B=B):
            return np.r_[F.res(x), np.abs(B @ F._parts(x))**2 - want]

        def jac(x, B=B):
            v = B @ F._parts(x)
            g = 2 * v.conj()[:, None] * B
            return np.vstack([F.jac(x), np.c_[g.real, -g.imag]])
        for i in at:                                                                      # a field at zero needs a first push
            v = F.b[i] @ F._parts(x)
            if abs(v) < 1e-3 and s:
                x[:r] += F.b[i].real * np.sqrt(s)
        q = least_squares(res, x, jac, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
        x = q.x
        z[:] = 0
        z[m.zero] = F.b @ F._parts(x)
        H = np.linalg.svd(F.hess(z[m.zero]), compute_uv=False)
        a = np.abs(z)**2
        print(f"  + {s:g}: error {np.abs(q.fun).max():.0e} | generators unbroken", int((generators(z)[2] < 1e-5).sum()), "| trio", {i: round(float(a[i]), 2) for i in TRIO[f]}, "| 231", round(float(a[231]), 1), "| largest", round(float(a.max()), 1), "| went to zero", [i for i in m.zero if a[i] < 1e-10 and i not in off], "| neutral masses from W", int((H > 1e-7).sum()), flush=True)
        if np.abs(q.fun).max() > 1e-9:
            print("   no solution found from here")
            break


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    globals()[sys.argv[1]](*sys.argv[2:])
