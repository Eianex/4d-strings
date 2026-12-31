# ruff: noqa: E501, E741
"""build-steps: which neutrino terms exist in M30 at three and four fields, with their computed numbers.

N = odd neutral field (right-handed neutrino), S = even neutral field (may take a value), odd under the stored parity.
Every four-field number is |lam|/pi, the coefficient of (g/M_P) A B C D (see build_mix.py, branch build-amp).
  python build_steps.py terms | seesaw      (needs the scripts and data of the line in PYTHONPATH)
"""

import sys
from collections import Counter, defaultdict

import numpy as np
from build_mix import light, s
from build_mix import odd as ODD
from m30_masses import Masses

NEU = [i for i in range(len(s.P)) if not s.col[i] and s.yy[i] == 0 and s.t3[i] == 0]
N = [i for i in NEU if ODD[i]]
S = [i for i in NEU if not ODD[i]]
NU = [i for i in s.comp(("1", 2, -3), (0, 0), 1) if ODD[i]]          # neutrino component of the odd L
NUB = [i for i in s.comp(("1", 2, 3), (0, 0), -1) if ODD[i]]         # its odd mirror
HU = [i for i in s.comp(("1", 2, 3), (0, 0), -1) if not ODD[i]]      # neutral component of H_u
HD = [i for i in s.comp(("1", 2, -3), (0, 0), 1) if not ODD[i]]


def by_charge():
    t = defaultdict(list)
    for i, p in enumerate(s.P):
        t[tuple(np.round(p * 720).astype(int) + 0)].append(i)
    return t


AT = by_charge()


def quartets(A, B, C, D):
    """Sets (a, b, c, d) with zero left charge and allowed H momentum, as a set of sorted index tuples with roles kept."""
    D = set(D)
    out = set()
    pq = [(a, b) for a in A for b in B if A is not B or a <= b]
    for a, b in pq:
        for c in C:
            p = -(s.P[a] + s.P[b] + s.P[c])
            if abs(p @ p - 2) > 1e-6:
                continue
            for d in AT.get(tuple(np.round(p * 720).astype(int) + 0), []):
                if d in D and (set(C) != D or c <= d):
                    h = s.H[[a, b, c, d]].sum(0) - 1
                    if abs(h.sum() - 1) < 1e-6 and np.abs(h).sum() < 1 + 1e-6:
                        out.add((a, b, c, d))
    return sorted(out)


def lam(Q, *t):
    """Quartic.lam, but exactly zero when the picture-change coefficient vanishes.

    There Quartic.lam multiplies 1e-16 by a pole of the Gamma functions and, in some orders of the fields,
    returns a false 1.150 pi or 2.301 pi instead of zero.
    """
    a, need = int(np.argmax(s.H[list(t)].sum(0))), -s.q[list(t)].sum(0)
    if max([abs(c) for (x, r), c in Q.C.items() if x == a and np.abs(Q.R[r] - need).max() < 1e-6], default=0) < 1e-9:
        return 0.0, True
    v, p = Q.lam(*t)
    assert not p, t
    return v, p


def number(Q, t):
    v, p = lam(Q, *t)
    return abs(v) / np.pi, p


def show(name, ts, Q, sets):
    vals = [(t, *number(Q, t)) for t in ts]
    good = [x for x in vals if x[1] > 1e-9 or x[2]]
    print(f"{name}: by charges {len(ts)}, non-zero {sum(x[1] > 1e-9 for x in vals)}, coefficient zero {sum(x[2] for x in vals)}")
    print("   sectors", dict(Counter(tuple(int(s.k[i]) for i in t) for t, _, _ in good)))
    print("   sizes", dict(sorted(Counter(round(float(x[1]), 3) for x in good).items())))
    for lab, on in sets.items():
        w = [(t, round(float(v), 3)) for t, v, p in good if all(ODD[i] or s.yy[i] or i in on for i in t)]
        print(f"   with the values of {lab}: {len(w)}", w[:12])
    return good


def terms():
    ms = Masses(0)
    sets = {v["label"]: {int(ms.perm[i]) for i in v["fields on (index of sixth_susy_yukawa.Model)"]} for v in ms.D["vacua"]}
    print("odd N", len(N), Counter(s.k[N].tolist()), "even S", len(S), "odd nu", len(NU), NU, "odd mirrors", NUB, "H_u", HU)
    hid = np.vstack(s.hidden + s.hid2)
    print("N without hidden non-abelian charge", [i for i in N if np.abs(hid @ s.P[i]).max() < 1e-6], "S", sum(np.abs(hid @ s.P[i]).max() < 1e-6 for i in S))
    f = {**{i: "N" for i in N}, **{i: "S" for i in S}, **{i: "L" for i in NU}, **{i: "H" for i in HU}, **{i: "Lb" for i in NUB}}
    cub = defaultdict(list)
    for t in s.triples:
        if all(i in f for i in t):
            cub["".join(sorted(f[i] for i in t))].append(t)
    for k, v in cub.items():
        print("three fields", k, len(v), "sectors", Counter(tuple(sorted(int(s.k[i]) for i in t)) for t in v), v[:16])
        for lab, on in sets.items():
            print("     with", lab, [t for t in v if all(f[i] != "S" or i in on for i in t)][:12])
    a = {i for t in cub["HLN"] for i in t if f[i] == "N"}
    b = {i for t in cub["NNS"] for i in t if f[i] == "N"}
    print("N with L H at first order", sorted(a), "| N with a first-order mass allowed", sorted(b), "| both", sorted(a & b))
    show("L L H H", quartets(NU, NU, HU, HU), ms.Q, sets)
    show("L H N S", quartets(NU, HU, N, S), ms.Q, sets)
    show("N N S S", quartets(N, N, S, S), ms.Q, sets)


def entries(ms, A, B, on):
    """Same list as Masses.entries, found by charge lookup: (row, column, fields on, coefficient, pole)."""
    ia, ib, out = {x: n for n, x in enumerate(A)}, {x: n for n, x in enumerate(B)}, []
    for i in A:
        for a, b, _ in s.of[i]:
            for j, f in ((a, b), (b, a)):
                if j in ib and f in on:
                    out.append((ia[i], ib[j], (f,), ms.cubic(i, j, f), False))
    done = set()
    for a, b, c, d in quartets(A, B, on, on):
        for i, j in {(a, b), (b, a)} if A is B else {(a, b)}:
            if (i, j, c, d) in done:
                continue
            done.add((i, j, c, d))
            v, p = lam(ms.Q, i, j, c, d)
            if abs(v) > 1e-9:
                out.append((ia[i], ib[j], (c, d), v * (0.5 if c == d else 1), p))
    return out


def spin_signs(Q):
    """The second fermion of a mass term is in the other spin state; sign of the spin lowering on each field."""
    low = Q.co(Q.fm[0] - Q.fp[0])[0]
    return np.array([Q.eps(low, Q.co(x)[0]) for x in Q.fp])


def direct():
    """First-order pairs N N' S in which both N have a first-order L H N."""
    lh = defaultdict(list)
    for t in s.triples:
        n, r = [i for i in t if i in N], [i for i in t if i in NU]
        if len(n) == len(r) == 1 and any(i in HU for i in t):
            lh[n[0]].append((r[0], next(i for i in t if i in HU)))
    out = []
    for t in s.triples:
        n = [i for i in t if i in N]
        if len(n) == 2 and any(i in S for i in t) and n[0] in lh and n[1] in lh:
            out.append((n, next(i for i in t if i in S), lh[n[0]], lh[n[1]]))
    return lh, out


def seesaw(g2=4 * np.pi / 25):
    """Light neutrinos of the three stored directions, through four fields, for an overall scale of the values."""
    from m30_light import points

    g, vu, mp = g2**0.5, 174.0, 2.435e18
    lh, both = direct()
    print("N with a first-order L H N:", {n: v for n, v in sorted(lh.items())})
    print("first-order N N' S with both N of that list:", both)
    part = {i: next(j for j in s.comp(("1", 2, -3), (0, 0), -1) if np.abs(abs(s.P[i] - s.P[j]) - abs(s.weak[0])).max() < 1e-6 and np.abs(s.q[i] - s.q[j]).max() < 1e-6 and np.abs(s.H[i] - s.H[j]).max() < 1e-6) for i in NU}
    print("electron partner of each neutrino (346, 347 are the tau's):", part)
    ms = Masses(0)
    eta = spin_signs(ms.Q)[N]
    for v in ms.D["vacua"]:
        on = sorted(int(ms.perm[i]) for i in v["fields on (index of sixth_susy_yukawa.Model)"])
        _, pts = points(s.P[on], 2)
        eN, eL, eH = entries(ms, N, N, on), entries(ms, NU, NUB, on), entries(ms, HU, HD, on)
        eN, poles = [t for t in eN if not t[4]], sum(t[4] for t in eN)
        third = {(a, b, h): ms.cubic(a, b, h) for b, w in lh.items() for a, h in w}
        four = {(NU.index(a), N.index(b), HU.index(h), x): lam(ms.Q, a, b, h, x)[0] for a, h, b, x in quartets(NU, HU, N, set(on))}
        for n, x in enumerate(pts):
            for smax in (6e-4, 6e-3) if n == 0 else (6e-4,):         # largest value over M_P
                X = dict(zip(on, x * (smax * 4 * np.pi / g) ** 2, strict=True))
                unit = g * g * mp / 4 / np.pi
                M = ms.matrix(eN, (61, 61), X, g) * unit * eta
                asym = abs(M - M.T).max() / abs(M).max()
                A, H = ms.matrix(eL, (len(NU), len(NUB)), X, g), ms.matrix(eH, (8, 8), X, g)
                ln, lu = light(A), light(H)
                T = np.zeros((len(NU), 61, 8), complex)
                for (a, b, h), c in third.items():
                    T[NU.index(a), N.index(b), HU.index(h)] += g * c
                for (a, b, h, f), c in four.items():
                    T[a, b, h] += g * g * c * X[f] ** 0.5 / 4 / np.pi**2
                T = np.einsum("abh,b,na,mh->nbm", T, eta, ln.conj(), lu.conj())
                assert asym < 1e-9, asym
                uu, sg, vh = np.linalg.svd(M)
                keep = sg > 1e-9 * sg[0]
                null = vh[~keep].conj()
                inv = np.linalg.pinv(M, rcond=1e-9)
                rng = np.random.default_rng(5)
                res, dirac, heavy = [], [], []
                for _ in range(100):
                    h = rng.normal(size=len(lu)) + 1j * rng.normal(size=len(lu))
                    D = T @ (h / np.linalg.norm(h)) * vu
                    heavy.append(np.linalg.norm(D @ vh[keep].conj().T, 2) / vu)
                    dirac.append(np.linalg.svd(D @ null.T, compute_uv=False)[:3] / vu if len(null) else np.zeros(3))
                    res.append(np.linalg.svd(D @ inv @ D.T, compute_uv=False)[:4] * 1e9)
                print(f"{v['label']} point {n} largest S/M_P {smax}: light nu {len(ln)}, light H_u {len(lu)}, asymmetry {asym:.1e}, poles {poles}, massless N {len(null)}, heavy N from {sg[keep].min():.1e} to {sg[0]:.1e} GeV")
                print("     Yukawa with heavy N, median", round(float(np.median(heavy)), 5), " with massless N, median", np.array2string(np.median(dirac, 0), precision=5), " seesaw masses with the heavy N in eV, median", np.array2string(np.median(res, 0), precision=6), "max", np.array2string(np.max(res, 0), precision=6))


def ladder():
    """Which seesaw steps (a, b, c) the charges and coefficients of M30 allow: a, b, c = values in L H N, L H N', N N'."""
    Q = Masses(0).Q
    lh, _ = direct()
    first = {n: 0 for n in lh}
    second = defaultdict(list)
    for a, h, n, f in quartets(NU, HU, N, S):
        if abs(lam(Q, a, h, n, f)[0]) > 1e-9:
            second[n].append((a, h, f))
    mass = defaultdict(list)
    for t in s.triples:
        n = tuple(sorted(i for i in t if i in N))
        if len(n) == 2 and any(i in S for i in t):
            mass[n, 1].append(next(i for i in t if i in S))
    for a, b, c, d in quartets(N, N, S, S):
        if abs(lam(Q, a, b, c, d)[0]) > 1e-9:
            mass[(a, b), 2].append((c, d))
    print("N with L H N:", sorted(first), "| N with L H N S:", sorted(second))
    res = defaultdict(list)
    for (n, c), f in mass.items():
        for a in ((0,) if n[0] in first else ()) + ((1,) if n[0] in second else ()):
            for b in ((0,) if n[1] in first else ()) + ((1,) if n[1] in second else ()):
                res[(*sorted((a, b)), c)].append((n, f[:2]))
    for k, v in sorted(res.items()):
        print("steps (L H N, L H N', N N') =", k, "power of S in m_nu:", k[0] + k[1] - k[2], "pairs", len(v), v[:6])
    good = sorted({i for n, _ in res[0, 1, 2] for i in n})
    print("couplings L H N S of the k = 1 fields:", [(x, round(float(number(Q, x)[0]), 3)) for x in quartets(NU, HU, [i for i in good if i in second], S) if number(Q, x)[0] > 1e-9])
    print("masses N N' S S' of the k = 1 pairs:", [(x, round(float(number(Q, x)[0]), 3)) for n, _ in res[0, 1, 2] for x in quartets([n[0]], [n[1]], S, S) if number(Q, x)[0] > 1e-9])
    print("Higgs of first-order L H N:", sorted({h for v in lh.values() for _, h in v}), "; of L H N S:", sorted({h for v in second.values() for _, h, _ in v}), "; of the top: 245, 246")


def lab():
    """E8 x E8 x E6 with exp(2 pi i Y1) in both E8: colour and weak force of block 1.

    Y = Y1 + one root of the other block, the choice with whole charges; k_Y = 2 (5/6 + 2) = 17/3.
    """
    import build_amp as ba

    w5 = np.linalg.inv(2 * np.eye(5) - np.eye(5, k=1) - np.eye(5, k=-1))[0]
    y1 = lambda x: -(np.array(ba.dynkin(x)[0]) @ w5)                     # noqa: E731
    r6 = 6 * ba.R8
    v = (ba.R8 @ ba.C8 @ ba.V8) / 6
    # a root is not a sum over SU(6) x SU(3) x SU(2) weights only through SU(6): compare the phases
    sg = next(e for e in (1, -1) if np.abs((e * y1(r6) - v) - np.round(e * y1(r6) - v)).max() < 1e-6)
    m = ba.matter(ba.massless())
    x = np.array([np.r_[k, w, r] for k, r, ps in m for w in ps])
    k, P, R = x[:, 0], x[:, 1:17], x[:, 17:]
    d1 = ba.dynkin(P[:, :8])
    col, weak = np.abs(d1[1]).max(1), d1[2][:, 0]
    grade = np.round(6 * v).astype(int) % 6
    for w in range(6):
        y2 = ba.R8[np.flatnonzero(grade == w)[0]]
        y = sg * y1(P[:, :8]) + P[:, 8:] @ ba.C8 @ y2 / 6
        whole = np.abs(y - weak / 2 - np.round(y - weak / 2))[col == 0].max() < 1e-6
        print("root of the other block of grade", w, "whole charges:", whole)
        if whole:
            break
    kinds = Counter(zip([ba.NAMES[tuple(z)] if (z >= 0).all() else "" for z in d1[1].tolist() and d1[1]], weak.tolist(), np.round(y, 4).tolist(), strict=True))
    print("matter weights", len(x), "; (highest colour weight, weak weight >= 0, Y): number", {z: n for z, n in sorted(kinds.items()) if z[0] and z[1] >= 0})
    neu = np.flatnonzero((col == 0) & (weak == 0) & (np.abs(y) < 1e-6))
    nu = np.flatnonzero((col == 0) & (weak == 1) & (np.abs(y + .5) < 1e-6))
    hu = np.flatnonzero((col == 0) & (weak == -1) & (np.abs(y - .5) < 1e-6))
    print("neutral", len(neu), Counter(k[neu].tolist()), "nu-type", len(nu), Counter(k[nu].tolist()), "H_u-type", len(hu), Counter(k[hu].tolist()))
    full = np.c_[P, R]
    at = {tuple(z): i for i, z in enumerate(full)}
    goal = np.r_[np.zeros(22, int), -3, -3, -3]
    sn = set(neu.tolist())

    def triples(A, B):
        out = []
        for a in A:
            for b in B:
                c = at.get(tuple(goal - full[a] - full[b]))
                if c in sn:
                    out.append((a, b, c))
        return out
    lhn, nnn = triples(nu, hu), [t for t in triples(neu, neu) if t[0] < t[1] < t[2]]
    have = {t[2] for t in lhn}
    print("L H N at first order", len(lhn), Counter(tuple(int(k[i]) for i in t) for t in lhn), "; neutral N in them", len(have))
    print("N N S at first order", len(nnn), Counter(tuple(sorted(int(k[i]) for i in t)) for t in nnn))
    good = [t for t in nnn if sum(i in have for i in t) >= 2]
    print("N N S with two N that have L H N:", len(good), Counter(tuple(sorted(int(k[i]) for i in t)) for t in good))
    byp = defaultdict(list)
    for i in neu:
        byp[tuple(P[i])].append(i)
    root = {tuple(z) for z in 18 * ba.R6}
    goals = [tuple(-6 + 6 * np.eye(3, dtype=int)[c]) for c in range(3)]

    def fourth(z):
        """Neutral fields that complete three fields to a term of four, by charges, H momentum and one E6 root."""
        return [i for i in byp.get(tuple(-z[:16]), []) if tuple(z[22:] + R[i, 6:]) in goals and tuple(z[16:22] + R[i, :6]) in root]
    sec = defaultdict(set)
    for a in nu:
        for h in hu:
            for n in neu:
                for f in fourth(full[a] + full[h] + full[n]):
                    sec[n].add(f)
    found = Counter()
    for n in have:
        for m in neu:
            if m in sec or m in have:
                for f in neu:
                    if fourth(full[n] + full[m] + full[f]):
                        found["y1 y1/M2" if m in have else "", "y1 y2/M2" if m in sec else ""] += 1
    print("by charges only: N with L H N S", len(sec), "; terms N N' S S' with N from L H N, by partner", dict(found))
    print("L H N and N N S share an N:", len(have & {i for t in nnn for i in t}))


def fixed():
    """Size of the values when an anomalous U(1) fixes it: sum X P = -(sum of all P)/12, |S|/M_P = g sqrt(X)/(4 pi)."""
    import json

    import m30_engine as eng
    from m30_values import DATA
    from scipy.optimize import linprog

    g = (4 * np.pi / 25) ** 0.5
    for d in json.loads((DATA / "sixth_susy.json").read_text())["strings"]:
        if d["label"] not in ("S1", "S2", "S4"):
            continue
        q = s if d["label"] == "S1" else eng.String(tuple(d["V"]))
        Y = np.array(d["Y"])
        ga = q.gauge
        sm = [f for f in eng.simple_factors(ga)]
        A = q.P.sum(0)
        neutral = np.flatnonzero(np.abs(q.P @ Y) < 1e-6)
        colour = [f for f in sm if len(f) == 6]
        neutral = [i for i in neutral if all(np.abs(f @ q.P[i]).max() < 1e-6 for f in colour)]
        print(d["label"], "anomaly vector squared", round(float(A @ A), 6), "neutral uncoloured fields", len(neutral))
        if A @ A < 1e-9:
            print("   no anomalous U(1): D = 0 leaves the overall size of S free")
            continue
        PP = q.P[neutral]
        r = linprog(np.ones(len(PP)), A_eq=PP.T, b_eq=-A / 12, bounds=(0, None), method="highs")
        print("   least sum of X", r.status, round(r.fun, 4), "largest X there", round(r.x.max(), 4), "=> root of the sum over M_P", round(g * r.fun**.5 / 4 / np.pi, 4), "largest single", round(g * r.x.max() ** .5 / 4 / np.pi, 4), "fields on", int((r.x > 1e-9).sum()))


def run(kind, t0, t1, tanb=10):
    """One-loop factor of the L L H H coefficient between two scales and the couplings at t1, t = ln mu."""
    from scipy.integrate import solve_ivp

    b = (41 / 10, -19 / 6, -7) if kind == "SM" else (33 / 5, 1, -3)
    sb = 1 if kind == "SM" else np.sin(np.arctan(tanb))

    def f(t, z):
        g1, g2, g3, yt, la, k = z
        if kind == "SM":
            dy = 4.5 * yt**2 - 17 / 20 * g1**2 - 9 / 4 * g2**2 - 8 * g3**2
            dl = 24 * la**2 - 6 * yt**4 + 3 / 8 * (2 * g2**4 + (g2**2 + .6 * g1**2) ** 2) + la * (12 * yt**2 - 9 * g2**2 - 9 / 5 * g1**2)
            dk = -3 * g2**2 + 6 * yt**2 + 4 * la
        else:
            dy = 6 * yt**2 - 13 / 15 * g1**2 - 3 * g2**2 - 16 / 3 * g3**2
            dl, dk = 0, -6 / 5 * g1**2 - 6 * g2**2 + 6 * yt**2
        return np.array([b[0] * g1**3, b[1] * g2**3, b[2] * g3**3, yt * dy, dl, dk]) / 16 / np.pi**2
    r = solve_ivp(f, (t0, t1), [.462, .652, 1.22, .94 / sb, .13, 0], rtol=1e-8)
    return np.exp(-r.y[5, -1]), r.y[:, -1]


def numbers():
    g, mp, v = (4 * np.pi / 25) ** 0.5, 2.435e18, 174.0
    mc, dmc = .236, .037                                                  # GeV at 2e16 GeV, arXiv:0712.1419, tables IV and V
    yc = mc / v
    print("g", round(g, 4), "y_c", round(yc, 5), "+-", round(dmc / v, 5), "; m_c/m_t", round(.235 / 74, 5), "(SM)", round(.236 / 92.2, 5), "(two Higgs, superpartners)")
    lo, hi = (mc - dmc) / v / 3.983 / g, (mc + dmc) / v / 3.161 / g
    print("a. S/M_P from the charm:", f"{lo:.2e} to {hi:.2e}", " S =", f"{lo * mp:.2e} to {hi * mp:.2e} GeV")
    print("   the same from the ratio to the top, y_c/y_t = N S/M_P:", f"{.235 / 74 / 3.983:.2e}", f"{.236 / 92.2 / 3.983:.2e}", f"{.235 / 74 / 3.161:.2e}")
    for k in ("SM", "MSSM"):
        z = [run(k, np.log(173), np.log(m))[0] for m in (1e12, 1e15)]
        print("   factor on m_nu from 1e12, 1e15 GeV down,", k, np.round(z, 3))
    for e in (lo, hi):
        S = e * mp
        y2 = [g * n * e for n in (3.161, 3.983)]
        M1, M2 = g * S, [g * n * S * e for n in (3.161, 3.983)]
        print(f"S/M_P {e:.2e}: M step 1 {M1:.2e}, M step 2 {M2[0]:.2e} to {M2[1]:.2e} GeV")
        ev = 1e9 * v * v
        print("   m_nu in eV without running: power 0 (y1 y2/M1, y2 y2/M2, or L L H H)", [f"{g * n * ev / mp:.1e}" for n in (3.161, 3.983)],
              "| power -1 (y1 y1/M1)", f"{g * g * ev / M1:.1e}", "| (y1 y2/M2)", f"{g * y2[0] * ev / M2[0]:.1e} to {g * y2[1] * ev / M2[0]:.1e}", "| power -2 (y1 y1/M2)", [f"{g * g * ev / m:.1e}" for m in M2])
    print("S/M_P that gives 0.050 eV with y1 y1/M1:", f"{g * v * v * 1e9 / .05 / mp:.2e}", "; with y1 y1/M2:", f"{(g * v * v * 1e9 / .05 / mp / 3.5) ** .5:.2e}")
    print("relation without S: m_nu = N g^2 v^3/(M_P m_c) =", [f"{n * g * g * v**3 / mp / mc * 1e9:.1e}" for n in (3.161, 3.983)], "eV")
    for e in (.05, .1):
        print(f"if the string fixes S/M_P = {e}: step 2 of quarks {3.161 * g * e:.3f} to {3.983 * g * e:.3f}; charm asks {np.log(yc / g) / np.log(e):.2f} values if every new coefficient were one; m_nu 0.05 eV asks power {np.log(.05 / (g * v * v * 1e9 / mp)) / np.log(e):.2f}")


if __name__ == "__main__":
    {"terms": terms, "seesaw": seesaw, "ladder": ladder, "lab": lab, "fixed": fixed, "numbers": numbers}[sys.argv[1]]()
