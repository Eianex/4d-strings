# ruff: noqa: E501, E701, E702, E731, E741
r"""build-anombrake: the anomalous charge sets the brake of a string (report build-anombrake.md)

m = K0 sqrt(x / k) P exp(-2 pi x / (k C)),  K0 = 5.27e17^3 (4 pi)^1.5 / M_P^2,  x = 1/alpha of our forces, k = copies of them (string coupling: 1/alpha_s = x / k)
windows : 1/alpha for hidden group C and k copies, P = 1; and k C asked by a given 1/alpha
number M1|M2|M61|M62|M30|M56|17|six : least number n of values of the product of hidden masses, by charges alone, for every simple hidden force kept whole; ceilings of 1/alpha
          M1, M2, M61, M62 need the label files CORE_TMP/<name>.pkl (allorders_labels.py; M61: generic_count_labels.py 7FC8358B7819:0:2); six needs CORE_TMP/one.pkl (build_nextmother.py one)
          room M1 | ask : what M1 needs with its hidden SU(3) whole, by charges; 1/alpha asked by the forces
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python build_anombrake.py <command>
"""
import os
import sys
from pathlib import Path

import numpy as np

MP = 2.435e18
K0 = 5.27e17**3 * (4 * np.pi)**1.5 / MP**2
EDGE = .141                                    # |phi| / M_P at X = 6 and 1/alpha_s = 24: the limit used for M56
LAM = 4.                                       # one more value multiplies a coupling by LAM |phi| / M_P (3.2 to 4.9 in build-rule6)


def grav(y, C, P=1.):
    """y = 1/alpha of the string"""
    return K0 * np.sqrt(y) * P * np.exp(-2 * np.pi * y / C)


def ceiling(m, C, P=lambda y: 1.):
    g = np.arange(1, 80, .01)
    v = np.array([grav(y, C, P(y)) for y in g])
    return float(g[v >= m].max()) if (v >= m).any() else 0.


def windows():
    print(f"K0 = {K0:.3g} GeV")
    print("group C k | 1/alpha for 1e9, 1e8, 4e7, 1e6 GeV | same with the gravitino 5 times larger or smaller, at 1e8")
    for nm, C in (("SU(2)", 2), ("SU(3)", 3), ("SU(4)", 4), ("SU(5)", 5), ("SU(6), SO(8)", 6)):
        for k in (1, 2, 3):
            print(nm, C, k, "|", *(round(k * ceiling(m, C), 1) for m in (1e9, 1e8, 4e7, 1e6)), "|", *(round(k * ceiling(m, C), 1) for m in (5e8, 2e7)))
    print("k C asked at 1e8 GeV, by 1/alpha (string coupling with k = 1) and P")
    for x in (18, 21, 24, 27):
        print(x, *(f"P {P:g}: {2 * np.pi * x / np.log(K0 * x**.5 * P / 1e8):.1f}" for P in (1, .1, 1e-2, 1e-3)))


COX = {"A": lambda r: r + 1, "D": lambda r: 2 * r - 2, "E": lambda r: {6: 12, 7: 18, 8: 30}[r]}


def blocks(R):
    left, out = set(range(len(R))), []
    while left:
        st, c = [left.pop()], []
        while st:
            a = st.pop(); c.append(a)
            n = [b for b in left if abs(R[a] @ R[b]) > 1e-6]
            left -= set(n); st += n
        out.append(R[c])
    return out


def kind(R):
    r, n = int(np.linalg.matrix_rank(R, tol=1e-6)), len(R)
    t = "A" if n == r * (r + 1) else "D" if n == 2 * r * (r - 1) else "E"
    return f"{t}{r}", COX[t](r), 2 / float(R[0] @ R[0])


def data(nm):
    """[(name, weights in an orthonormal frame, multiplicity, roots, mask of our neutral fields, mask of the roots that do not feel us, copies k, even mask or None)]"""
    S = Path(os.environ.get("CORE_TMP", "."))
    if nm in ("M1", "M2", "M61", "M62"):
        import pickle

        from hidden_index_rule import sm_index
        d = pickle.load(open(S / f"{nm}.pkl", "rb"))
        w, V = np.linalg.eigh(np.array(d["gram"], float)); E = V * np.sqrt(np.clip(w, 0, None)); U = d["U"]
        P, m, ne, o1, o2 = [], [], [], [], []; ye = np.array(d["y"], float)
        for x in d["mult"]:
            for h, t in zip(np.array(x["high"]), x["types"], strict=True):
                P.append(h @ E / U); m.append(sm_index(tuple(int(z) for z in t))[2]); ne.append(not any(t)); t = [int(z) for z in t]; o1.append([t[0] - t[1], h @ np.array(d["gram"], float) @ ye / U]); o2.append([t[0] + t[1], t[2]])
        P = np.array(P); q = np.linalg.qr((np.array(d["sm"], float) @ E / U).T)[0]; P = P - (P @ q) @ q.T    # only the highest weight of each multiplet of ours is stored: keep the rest of its charge
        assert np.abs(np.array(m) @ P - np.array(d["trace"], float) @ E / U).max() < 1e-9
        R = []                                                                  # hidden simple factors: all roots from the simple ones
        for f in d["factors"]:
            s = np.array(f["simple"], float) @ E / U
            if np.abs(s @ E.T @ np.array(d["y"], float)).max() > 1e-6 * U: print("factor with hypercharge left out"); continue
            z = {tuple(np.round(q, 6) + 0.): q for q in np.r_[s, -s]}
            while True:
                new = {tuple(np.round(v, 6) + 0.): v for a in list(z.values()) for r in s for v in (a - 2 * (a @ r) / (r @ r) * r,)}
                if set(new) <= set(z): break
                z |= new
            R += list(z.values())
        tr = np.array(d["trace"], float) @ E / U
        return [(nm, P, np.array(m), np.array(R).reshape(-1, 22), np.array(ne), np.ones(len(R), bool), 2, tr, (np.array(o1, float), np.array(o2)))]
    if nm == "M56":
        import core_check70 as K
        import core_forces56 as F
        w, V = np.linalg.eigh(K.G); E = V * np.sqrt(np.clip(w, 0, None))
        P, R, n = K.P @ E, K.ROOTS @ E, ~K.Q.any(1)
        q = np.round(np.c_[K.ROOTS @ K.G @ K.OUR.T, 6 * K.ROOTS @ K.G @ K.Y]).astype(int)
        our = K.OUR @ E
        hid = (np.abs(R @ our.T) < 1e-6).all(1) & (q[:, -1] == 0)
        ev = np.zeros(len(P), bool); ev[F.C] = True
        z = (P @ np.vstack([our, K.Y @ E]).T, np.zeros((len(P), 1)))
        return [("M56, parity", P, np.ones(len(P)), R, ev, hid, 1, None, z), ("M56", P, np.ones(len(P)), R, n, hid, 1, None, z)]
    if nm == "M30":
        import json

        from sixth_susy_yukawa import Model
        d = json.loads((Path(__file__).resolve().parents[1] / "data" / "sixth_susy.json").read_text())["strings"][0]
        M = Model("e6", d["V"], d["c"], d["w"], d["Y"]); G = np.vstack([M.c, M.w, M.Y[None]])
        return [(nm, M.P, np.ones(len(M.P)), M.g, (np.abs(M.P @ G.T) < 1e-4).all(1), (np.abs(M.g @ G.T) < 1e-4).all(1), 1, None, (M.P @ G.T, np.zeros((len(M.P), 1))))]
    if nm == "17":
        import build_17 as B
        from build_planefam import SM
        s, _ = B.load17(); f = s.s
        w = np.array(s.w)
        both = np.array(s.D) if hasattr(s, "D") else SM
        r = np.round(f.roots @ both.T, 6)
        return [("17", f.X, np.array(f.m, float), f.roots, (w == 0).all(1), (np.abs(r) < 1e-6).all(1), 2, None, (w, np.zeros((len(w), 1))))]
    import pickle

    import sixth_susy_engine as SS
    L, out = SS.left("E8E8E6"), []
    for V, f, _ in pickle.load(open(S / "one.pkl", "rb")):
        if not any(z[1] == 3 and z[2] == 0 for z in f): continue
        X, g = np.array([p for _, p, _, _ in SS.chirals(L, V)]), SS.gauge(L, V)
        e = max(blocks(g[(abs(g[:, L.off[1]:]) < 1e-6).all(1)]), key=len)
        out.append((str(tuple(int(z) for z in V)), X, np.ones(len(X)), g, (np.abs(X @ e.T) < 1e-6).all(1), (np.abs(g @ e.T) < 1e-6).all(1), 1, None, (X @ e[:6].T if np.linalg.matrix_rank(e[:6]) == 6 else X @ np.linalg.svd(e, full_matrices=False)[2][:6].T, np.zeros((len(X), 1)))))
    return out


def number(*names):
    from scipy.optimize import linprog
    for nm in names:
        for t, P, m, R, ne, hr, k, tr, O in data(nm):
            A = m @ P if tr is None else tr
            print(f"== {t}: fields {int(m.sum())}, neutral under us {len({tuple(q) for q in np.round(P[ne], 4)})}, anomalous charge squared {float(A @ A):.3f}")
            for H in sorted(blocks(R[hr]), key=len, reverse=True):
                g, C, lev = kind(H); r = H[0]
                T = float((m * (P @ r)**2).sum()) * lev**2 / 4                  # pairs: index of all the matter, a pair N + Nbar counts 1
                F = P[ne & (np.abs(P @ H.T) < 1e-6).all(1)]
                F = F[np.unique(np.round(F, 5), axis=0, return_index=True)[1]]
                u, sv, vt = np.linalg.svd(F, full_matrices=False) if len(F) else (None, np.zeros(0), None)
                B = vt[sv > 1e-3] if len(F) else np.zeros((0, P.shape[1]))      # the span of the neutral charges; what is left of A must vanish
                off = np.abs(A - (A @ B.T) @ B).max()
                z = linprog(np.ones(len(F)), A_eq=(F @ B.T).T, b_eq=-(B @ A) / 12, bounds=(0, None)) if len(F) and off < 1e-3 else None
                ok = z is not None and z.status == 0 and z.x.sum() < 1e3
                HB = np.linalg.svd(H, full_matrices=False); HB = HB[2][HB[1] > 1e-6]
                W = (m * (P @ r)**2) @ P; W = W - (W @ HB.T) @ HB               # universality: sum of index x charge = level x A / 12
                uni = float(np.abs(lev**2 * W / 2 - lev * A / 12).max())
                net = {}                                                        # without partner: opposite under H and under all our charges
                for q, o, e, a in zip(np.round(P @ HB.T, 3) + 0., np.round(O[0], 3) + 0., O[1], m, strict=True):
                    v = np.r_[q, o]; x = (tuple(v), tuple(e)); z0 = (tuple(-v + 0.), tuple(e)); net[x] = net.get(x, 0) + a; net[z0] = net.get(z0, 0) - a
                rh = HB @ r
                chi = sum(v * float(np.array(q[0][:len(rh)]) @ rh)**2 for q, v in net.items() if v > .5) * lev**2 / 4
                head = f"  {g} level {lev:.0f} C {C} | matter {T:.1f} (grows alone below {3 * C}) | anomaly check {uni:.0e} | of it without partner {chi:.1f} | neutral charges that may be on {len(F)} |"
                if not ok: print(head, "D = 0 impossible with it whole" if np.abs(A).max() > 1e-6 else "no neutral charge", "" if T > 1e-6 else f"no matter, ceiling at 1e8 GeV {k * ceiling(1e8, C):.1f}"); continue
                low = z.fun                                                     # by the anomaly alone; besides, a massless pair needs one value at least
                z = linprog(np.ones(len(F)), A_ub=-np.ones((1, len(F))), b_ub=[-T], A_eq=(F @ B.T).T, b_eq=-(B @ A) / 12, bounds=(0, None))
                n = z.x[z.x > 1e-9]
                own = lambda y, n=n, T=T, C=C: min(1., float(np.exp((T * np.log(1.16) + (n * np.log(np.minimum(1, LAM * np.sqrt(n / 4 / np.pi / y)))).sum()) / C)))
                edge = lambda y, n=n, T=T, C=C: min(1., float(np.exp((T * np.log(1.16) + n.sum() * np.log(LAM * EDGE * np.sqrt(24 / y))) / C)))
                print(head, f"n: anomaly {low:.2f}, with one per pair {n.sum():.2f} | P at 1/alpha 24 with the size of the anomaly {own(24 / k):.2g}, at the edge {edge(24 / k):.2g} | highest 1/alpha at 4e7, 1e8 GeV: anomaly", *(f"{k * ceiling(q, C, own):.1f}" for q in (4e7, 1e8)), "edge", *(f"{k * ceiling(q, C, edge):.1f}" for q in (4e7, 1e8)))


def room(nm="M1", C0=3):
    """by charges alone, with the hidden force of size C0 whole: are its D conditions met leaving only our forces, and how many values do the octet, the triplet and the other pairs cost?"""
    from collections import Counter

    from scipy.optimize import linprog
    _, P, m, R, ne, hr, k, A, O = data(nm)[0]
    H = next(h for h in blocks(R[hr]) if kind(h)[1] == C0)
    F = P[ne & (np.abs(P @ H.T) < 1e-6).all(1)]
    F = F[np.unique(np.round(F, 5), axis=0, return_index=True)[1]]
    vt = np.linalg.svd(F, full_matrices=False); B = vt[2][vt[1] > 1e-3]; f, a = F @ B.T, B @ A
    lp = lambda c, b: linprog(c, A_eq=f.T, b_eq=b, bounds=(0, None))
    z = [lp(-e, -a / 12) for e in np.eye(len(f))]
    on = [i for i, v in enumerate(z) if v.status == 3 or v.status == 0 and v.fun < -1e-6]
    rank = lambda v: int(np.linalg.matrix_rank(v, tol=1e-4))
    print(f"{nm}, hidden force of size {C0} whole: {len(on)} of {len(F)} charges can be on with D = 0; they break {rank(f[on])} of {rank(P) - rank(H) - 1} other directions")
    fo = f[on]; short = lambda b: linprog(np.ones(len(fo)), A_eq=fo.T, b_eq=b, bounds=(0, None))
    fam = {"octet": (0, 0, 2, 0), "triplet": (0, 0, 0, 2)}
    rows = {n: np.flatnonzero((np.abs(O[0][:, 0] - z[0]) < 1e-6) & (np.abs(O[0][:, 1]) < 1e-3) & (O[1] == z[2:]).all(1)) for n, z in fam.items()}
    for n, I in rows.items():
        for i in I:
            q = 2 * P[i]; z = short(-(B @ q)) if np.abs(q - (q @ B.T) @ B).max() < 1e-3 else None
            print(f"  {n}: mass term from", "no number of values" if z is None or z.status else f"{z.fun:.2f} values")
    cnt = Counter()                                                             # everything of ours with a partner of opposite charges under us and the hidden force
    for o, e, w in zip(np.round(O[0], 3) + 0., O[1], m, strict=True):
        if any(o) or any(e): cnt[(tuple(int(z) for z in e), tuple(float(z) for z in o))] += int(round(w))
    print("  content of ours (states)", {str(k): v for k, v in cnt.items()})


def ask():
    """1/alpha that the forces ask with superpartners at m_S: one octet and one triplet close the gap, c = families (5 + 5bar) x factors of ten below the string lower 1/alpha. One loop, all superpartners at m_S, gauginos too; M_string 5e17"""
    a0 = np.array([59.0, 29.6, 8.45]); sm, su = np.array([41 / 10, -19 / 6, -7.]), np.array([33 / 5, 1., -3.])
    for mS in (4e7, 1e8, 1e9):
        r = a0 - (sm * np.log(mS / 91.2) + su * np.log(5e17 / mS)) / 2 / np.pi
        t = (r[1] - r[0]) * np.pi, (r[2] - r[0]) * 2 * np.pi / 3
        print(f"m_S {mS:.0e}: 1/alpha at the string {np.round(r, 1)}; triplet at {5e17 * np.exp(-t[0]):.1e}, octet at {5e17 * np.exp(-t[1]):.1e} GeV; each family x factor of ten takes {np.log(10) / 2 / np.pi:.3f}", "| to go down to", {x: round(float((r[0] - x) * 2 * np.pi / np.log(10)), 1) for x in (22.9, 20.6, 15.4, 13.9)})


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
