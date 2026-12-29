# ruff: noqa: E501, E741
r"""CORE-50: M55 = daughter 171 of the one-line daughters of M50  (report core-m55.md, R11680 to R11699)

  left   which forces survive when every massless scalar neutral under the common colour, the common weak force and Y is on; do they act on ordinary matter, are they anomalous; which massless scalars feel them
  baryon  reading 0 in whole numbers: the surviving force B', every copy and mirror by its value, anomalies, scalars that feel it
  control the same count on M50 with four weak copies
Needs data/core_m50.json and data/core_diag.json (git sparse-checkout add).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_m55.py left | baryon | control
"""
import json
import sys
from collections import Counter
from fractions import Fraction as Q

import core_diag as D
import core_m50 as M
import numpy as np

DATA = D.DATA


def string():
    r = json.load(open(f"{DATA}/core_m50.json"))["one line"][171]
    return [np.array(r["A"]) / 3]


def readings():
    return [k for k in json.load(open(f"{DATA}/core_diag.json")) if k["string"] == ["one", 171]]


def null(A, tol=1e-7):
    _, s, v = np.linalg.svd(np.atleast_2d(A))
    return v[(s > tol).sum():]


def nice(u):
    """vector in small whole numbers"""
    u = u / np.abs(u)[np.abs(u) > 1e-6].min()
    for m in range(1, 13):
        if np.abs(m * u - np.round(m * u)).max() < 1e-5:
            return np.round(m * u).astype(int)
    return np.round(u, 4)


def left():
    As = string()
    st = M.spectrum(As)
    _, fer, sca = M.split(st)
    F = D.Fields(As)
    PF, mF = np.array([p for _, _, p, _ in fer]), np.array([m for *_, m in fer])
    PS, mS, kS = np.array([p for _, _, p, _ in sca]), np.array([m for *_, m in sca]), np.array([k for k, *_ in sca])
    T = mF @ PF
    print("anomalous direction (sum of the charges of the fermions):", np.round(T, 3).tolist())
    for z, k in enumerate(readings()):
        col, weak, y, sg = np.array(k["colour"]), np.array(k["weak"]), np.array(k["6Y"]) / 6, k["sign"]
        sup, nn = [], 0                                                   # weights present in the invariant scalars
        for mod in F.sca.values():
            V = F.space(F.diag(col, weak, y, mod), mod)
            if len(V):
                nn += len(V)
                sup.append(mod[1][(np.abs(V) > 1e-9).any(0)])
        sup = np.concatenate(sup)
        fix = np.r_[col.reshape(-1, 16), weak, [y]]
        U = null(np.r_[sup, fix])
        print(f"reading {z}: neutral scalars {nn} (fields and conjugates); charges that commute with our forces and that none of them feels: {len(U)}")
        lab = D.labels(PF, col, weak, y, sg)
        sl = D.labels(PS, col, weak, y, sg)
        for u in U:
            n = nice(u)
            q, s = PF @ n, PS @ n
            print("   charge", n.tolist(), "; anomaly (sum, sum of cubes, with colour, with weak, with Y^2):", [round(float(x), 6) for x in (mF @ q, mF @ q**3, mF @ (q * (PF @ col[:, 0].sum(0))**2), mF @ (q * (PF @ weak.sum(0))**2), mF @ (q * (PF @ y)**2))])
            vals = {}
            for nm, a in {"Q": (0, 1, 1, 1), "u": (1, 0, 0, -4), "d": (1, 0, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6)}.items():
                a = a if sg == 1 else M.CJ(a)                              # the hand used by core_diag's tables
                a = (a[0], a[1], a[2], sg * a[3])
                c = Counter()
                for i in np.nonzero((lab == a).all(1))[0]:
                    c[round(float(q[i]), 3)] += int(mF[i])
                for i in np.nonzero((lab == tuple(-x for x in a)).all(1))[0]:
                    c[round(-float(q[i]), 3)] -= int(mF[i])
                vals[nm] = {str(Q(x).limit_denominator(100)): m for x, m in sorted(c.items()) if m}
            print("     net copies by this charge (weights of one state, bigger representations included):", vals)
            on = np.abs(s) > 1e-6
            c = Counter()
            for i in np.nonzero(on)[0]:
                em = Q(int(sl[i][3] + 3 * sl[i][2]), 6)
                c["colour weight not 0" if sl[i][:2].any() else f"colour weight 0, electric charge {em}", int(kS[i])] += int(mS[i])
            print("     scalar states that feel it:", dict(c))
            e0 = (np.abs(sl[:, :2]).max(1) == 0) & (sl[:, 3] + 3 * sl[:, 2] == 0) & on
            print("     of them without colour weight and electric charge:", Counter((int(kS[i]), tuple(np.round(s[i:i + 1], 3)), tuple(sl[i].tolist())) for i in np.nonzero(e0)[0]))


def baryon():
    """reading 0, exact: B' = (0^8; -1, -1, -1, -1, 1, 1, 3, 3) / 3, the surviving force plus a multiple of Y; every copy and mirror by its value, in whole numbers"""
    st = M.spectrum(string())
    vec, fer, sca = M.split(st)
    k = readings()[0]

    def twelve(x):
        x = 12 * np.array(x)
        assert np.abs(x - np.round(x)).max() < 1e-6
        return np.round(x).astype(int)

    def exact(z, d):
        assert (z % d == 0).all()
        return z // d
    b = np.array([0] * 8 + [-1] * 4 + [1, 1, 3, 3])                    # 3 B'
    col, weak, y = twelve(k["colour"]) // 12, twelve(k["weak"]) // 12, np.array(k["6Y"]).astype(int)
    x = np.array([0, 0, 1, -1, -1, 1, 0, 0, 2, 2, 2, 2, -2, -2, -4, -4])
    assert (3 * x + y == -5 * b).all()                                     # charge of `left` + 2 Y = -5 B'
    print("products of 3B' with the roots of colour and weak force:", (col.reshape(-1, 16) @ b).tolist(), (weak @ b).tolist(), "; with 6Y", int(b @ y), "; |B'|^2 =", Q(int(b @ b), 9), "; level 2|B'|^2 =", Q(2 * int(b @ b), 9))
    c1, c2, t2 = col[:, 0].sum(0), col[:, 1].sum(0), weak.sum(0)
    print("gauge bosons that feel B':", int((np.abs(np.array(vec) @ b) > 1e-6).sum()), "of", len(vec))
    for name, S in (("fermions", fer), ("scalars", sca)):
        P, m = twelve([p for _, _, p, _ in S]), [x for *_, x in S]
        w = Counter()
        for *a, c in zip(exact(P @ c1, 12).tolist(), exact(P @ c2, 12).tolist(), exact(P @ t2, 12).tolist(), exact(P @ y, 12).tolist(), exact(P @ b, 12).tolist(), m, strict=True):
            w[(*a[:4], Q(a[4], 3))] += c
        out = {}
        for a in w:                                                        # copies of highest weights, one value of B' at a time
            if min(a[:3]) >= 0:
                x = sum(e * f * w.get((a[0] + s[0], a[1] + s[1], a[2] + d, *a[3:]), 0) for s, e in D.WEYL for d, f in ((0, 1), (2, -1)))
                if x:
                    out[a] = x
        if name == "fermions":
            print("  fermions, (colour, weak, 6Y), B': copies, mirrors, net")
            for a in sorted(out, key=str):
                cj = (a[1], a[0], a[2], -a[3], -a[4])
                n = out[a] - out.get(cj, 0)
                if n > 0:
                    print("   ", a[:3], a[3], " B' =", a[4], ":", out[a], out.get(cj, 0), n)
            f = np.array(m)
            q, yy = P @ b // 12, P @ y // 12
            print("  sums over all fermions, with 3B' and 6Y: B', B'^3, B' Y^2, B'^2 Y, B' colour^2, B' weak^2, Y:", [int(x) for x in ((f * q).sum(), (f * q**3).sum(), (f * q * yy**2).sum(), (f * q**2 * yy).sum(), (f * q * (P @ c1 // 12)**2).sum(), (f * q * (P @ t2 // 12)**2).sum(), (f * yy).sum())])
            T = (f[:, None] * P).sum(0)
            print("  product with the anomalous direction:", int(T @ b))
        else:
            c = Counter()
            for a, n in w.items():
                em = a[3] + 3 * a[2]
                c["colour weight" if a[0] or a[1] else "no colour weight, charge " + ("0" if em == 0 else "not 0"), "B' = 0" if a[4] == 0 else "B' not 0"] += n
            print("  scalar states (field and conjugate):", dict(c))
            print("  scalars that feel B', (colour, weak, 6Y), B', copies:", sorted((a[:3], a[3], str(a[4]), n) for a, n in out.items() if a[4] > 0))
    P = twelve([p for _, _, p, _ in sca])
    on = P[(np.abs(P @ c1) + np.abs(P @ c2) + np.abs(P @ (y + 3 * t2))) == 0]
    print("  colourless, chargeless scalar states, copies at equal fixed points once:", len(on), "; with B' not 0:", int((on @ b != 0).sum()), "; charges left when all of them, Higgs doublets included, are on (electric charge is one):", 16 - np.linalg.matrix_rank(np.r_[on, 12 * col.reshape(-1, 16)]))


def control():
    """M50 with one colour and four weak copies, where core_diag finds no force left over: the same count must give none"""
    F = D.Fields([])
    done = set()
    for k in json.load(open(f"{DATA}/core_diag.json")):
        if k["string"][0] != "M50" or (k["m"], k["n"]) in done:
            continue
        done.add((k["m"], k["n"]))
        col, weak, y = np.array(k["colour"]), np.array(k["weak"]), np.array(k["6Y"]) / 6
        sup = [mod[1][(np.abs(V) > 1e-9).any(0)] for mod in F.sca.values() if len(V := F.space(F.diag(col, weak, y, mod), mod))]
        print("M50", (k["m"], k["n"]), "charges left over:", len(null(np.concatenate([*sup, col.reshape(-1, 16), weak, [y]]))))


if __name__ == "__main__":
    for a in sys.argv[1:] or ["left", "baryon", "control"]:
        print("==", a)
        {"left": left, "baryon": baryon, "control": control}[a]()
