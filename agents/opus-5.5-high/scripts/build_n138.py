# ruff: noqa: E501, E741, B023
r"""build-n138: can the right-handed weak force of a string without superpartners and without tachyon break at a high scale?  (report build-n138.md)

A massless scalar lives in the unshifted classes V_g (p^2 = 2, p.d integer); the tachyon in V_g + d (p^2 = 5/3).  Breaker: scalar without colour, weak charge or Y that is charged under
an unbroken root which carries Y (those roots are the W_R, or the coloured ones of SU(4)).

scan DEPTH1 START SECONDS : every string inside the depth rule with this first block: families, breaker (n138_DEPTH1.pkl in $NOSUSY13; START 0 begins)
sum DEPTH1                : tables of the scan
group DEPTH1              : the distinct contents that are clean and breakable: confinement, first-order masses
why [IDX..]               : where the breaker gets its R-parity from
vac IDX TOR DEPTH1        : content, D = 0 with the breaker on, one-loop b of the hidden groups
dzero, old                : D = 0 with the sign of the one-loop term, for the clean and breakable, and for N138 and its sisters
meet, top                 : one free scale M_R and the three forces; the top with one copy
hidden IDX                : flavours of each hidden group of a string of the chosen construction, and what a pair condensate would carry
Run: NOSUSY13=<scratch> PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_n138.py <command>;  needs rule.pkl (build_notachyon.py list)
"""
import collections
import pickle
import sys
import time

import numpy as np
from build_nosusytop import content, net
from build_notachyon import SCR, build
from build_planefam import BASE, SM, orth
from nosusy_z3_class import algebra

C = collections.Counter
Y = orth(np.r_[SM[3] / 6, np.zeros(14)][None])[0]
B = orth(BASE)
D = np.vstack([BASE, np.r_[SM[3], np.zeros(14)]])
G = np.vstack([B, Y])
CLEAN = {k: 3 for k in "QudLe"}


def zero(X, W):
    return (np.abs(X @ W.T) < 1e-7).all(1)


def breaker(st):
    """(neutral scalars that see an unbroken root with Y, are all such roots broken by them)"""
    X, r = st.b.X, st.roots
    r = r[np.abs(r @ Y) > 1e-6]
    N = X[zero(X, G)]
    if not len(r):
        return None, None
    a = np.abs(N @ r.T) > 1e-6
    return int(st.b.m[zero(X, G)][a.any(1)].sum()), bool(a.any(0).all())


def scan(depth1="28", start="0", seconds="95"):
    t0 = time.time()
    out, P8, P6 = pickle.load(open(SCR / "rule.pkl", "rb"))
    use = [o for o in out if o[0][0] == 1 and o[0][2][0] == int(depth1)]
    f, i = SCR / f"n138_{depth1}.pkl", int(start)
    res = pickle.load(open(f, "rb")) if i else {}
    assert len(res) == 3 * i
    while i < len(use) and time.time() - t0 < float(seconds):
        for tor in range(3):
            st = build(use[i], P8, P6, tor)
            assert not st.tachyons and st.anomaly()[0] < 1e-9
            res[i, tor] = (st.name(), net(content(st.f, D)), breaker(st), min(use[i][7]))
        i += 1
    pickle.dump(res, open(f, "wb"))
    print("depth", depth1, "done", i, "of", len(use), flush=True)


def summary(depth1="28"):
    res = pickle.load(open(SCR / f"n138_{depth1}.pkl", "rb"))
    print("## first block depth", depth1, ": spectra", len(res), "; tachyons 0 in all")
    kind = lambda n: "three clean" if n == CLEAN else "clean, other number" if set(n) <= set("QudLe") and len(set(n.values())) < 2 and len(n) in (0, 5) else "net Q 3, not clean" if n.get("Q") == 3 else "other"  # noqa: E731
    t = C((kind(r[1]), "no root with Y" if r[2][0] is None else "breaks" if r[2][1] else "partly" if r[2][0] else "no breaker") for r in res.values())
    for k, v in sorted(t.items()):
        print("  ", *k, v)
    q = C(str(r[1]) for r in res.values() if r[1].get("Q") == 3 and r[2][1])
    print("   breakable with net Q 3:", q.most_common(6))


def hidden(idx="138"):
    from build_notachyon import distinct
    for key, st, _, _ in distinct():
        if str(key[0]) != idx:
            continue
        al = [(n, x) for n, x in algebra(st.roots) if np.abs(x @ B.T).max() < 1e-6]
        R = next(x for _, x in al if np.abs(x @ Y).max() > 1e-6)
        print(key, st.name())
        for i, (n, x) in enumerate(al):
            W = st.f.X @ x.T
            for tag, o in (("fermions", st.f), ("scalars", st.b)):
                W = np.round(o.X @ x.T).astype(int)
                c = C()
                for w, X, m in zip(W, o.X, o.m, strict=True):
                    if w.any() and (w >= 0).all():
                        c["".join(map(str, w)), int(round(X @ BASE[2] / 1)), int(round(X @ R[0])), int(round(6 * X @ Y))] += int(m)
                print(i, n, tag, "(highest weight, 2 T3 left, 2 T3 right, 6Y): number", dict(sorted(c.items())))


def group(depth1="28", part="0", parts="1"):
    """the clean and breakable spectra, one for each content of charges: confinement of the loose charges, first-order masses"""
    from build_nosusy13 import confined
    from build_nosusytop import tops
    from build_notachyon import charge
    res = pickle.load(open(SCR / f"n138_{depth1}.pkl", "rb"))
    out, P8, P6 = pickle.load(open(SCR / "rule.pkl", "rb"))
    use = [o for o in out if o[0][0] == 1 and o[0][2][0] == int(depth1)]
    seen = {}
    for (i, tor), r in res.items():
        if r[1] == CLEAN and r[2][1]:
            st = build(use[i], P8, P6, tor)
            k = st.name(), tuple(sorted(content(st.f, D).items())), tuple(sorted(content(st.b, D).items()))
            seen.setdefault(k, []).append(((i, tor), st, r))
    print("clean and breakable", sum(map(len, seen.values())), "; distinct contents", len(seen), flush=True)
    rows = []
    for v in seen.values():
        (i, tor), st, r = v[0]
        al = algebra(st.roots)
        hid = [(n, x) for n, x in al if np.abs(x @ B.T).max() < 1e-6 and np.abs(x @ Y).max() < 1e-6]
        P = np.vstack([st.f.X, st.b.X])
        c = confined(P, charge(P, Y), hid)
        t = dict(tops(st, D))
        rows.append(((i, tor), len(v), r[0], r[2][0], c, t))
        print((i, tor), "x", len(v), r[0], "u1", 22 - sum(len(x) for _, x in al), "| breakers", r[2][0], "| confined by", c, "| masses", t, flush=True)
    pickle.dump(rows, open(SCR / f"group_{depth1}.pkl", "wb"))


def get(depth1, i, tor=0):
    out, P8, P6 = pickle.load(open(SCR / "rule.pkl", "rb"))
    return build([o for o in out if o[0][0] == 1 and o[0][2][0] == int(depth1)][int(i)], P8, P6, int(tor))


def flat(st, need=True, sign=True):
    """D = 0 for the 22 charges with neutral scalars (colour, weak, Y).  With sign: sum X |phi|^2 = - c tr, c >= 0 (one-loop term, as with superpartners).  need: largest share of the breaker, else total size"""
    from scipy.optimize import linprog
    ne = zero(st.b.X, G)
    Q = st.b.X[ne]
    r = st.roots[np.abs(st.roots @ Y) > 1e-6]
    br = (np.abs(Q @ r.T) > 1e-6).any(1) if len(r) else np.zeros(len(Q), bool)
    tr = st.f.m @ st.f.X
    k = len(Q)
    z = linprog(-np.r_[br.astype(float) if need else np.ones(k), 0], A_ub=np.r_[np.ones(k), 0][None], b_ub=[1], A_eq=np.hstack([Q.T, tr[:, None]]), b_eq=np.zeros(22), bounds=[(0, None)] * k + [(0 if sign else None, None)], method="highs")
    if z.status:
        return z.message, 0
    must = linprog(np.zeros(k), A_eq=Q.T, b_eq=-tr, bounds=[(0, None)] * k, method="highs").status == 0    # the one-loop term cancelled
    return round(-float(z.fun), 5), must


def dzero(depth1="28", start="0", stop="999"):
    """D = 0 with the breaker on, for all the clean and breakable spectra"""
    res = pickle.load(open(SCR / f"n138_{depth1}.pkl", "rb"))
    out, P8, P6 = pickle.load(open(SCR / "rule.pkl", "rb"))
    use = [o for o in out if o[0][0] == 1 and o[0][2][0] == int(depth1)]
    ks = [k for k, r in res.items() if r[1] == CLEAN and r[2][1]][int(start):int(stop)]
    c = C()
    for i, tor in ks:
        st = build(use[i], P8, P6, tor)
        c[flat(st)] += 1
    print("clean and breakable", len(ks), "; (largest share of the breaker with D = 0, one-loop term can be cancelled at all): how many", dict(c), flush=True)


def old():
    """the sign of the one-loop term for the strings of the chosen construction"""
    from build_notachyon import distinct
    for key, st, r, _ in distinct():
        print(key[0], r[2], "with the sign: size", *flat(st, False), "| free sign: size", flat(st, False, False)[0], "| breaker", flat(st)[0])


def vac(i="759", tor="0", depth1="28"):
    """content, the breaker, D = 0 for the 22 charges with it switched on, what stays unbroken, flavours and one-loop b of the hidden groups"""
    from build_nosusy13 import confined
    from build_nosusytop import short
    from build_notachyon import charge
    from scipy.optimize import linprog
    st = get(depth1, i, tor)
    al = algebra(st.roots)
    hid = [(n, x) for n, x in al if np.abs(x @ B.T).max() < 1e-6 and np.abs(x @ Y).max() < 1e-6]
    print("##", i, tor, st.name(), "| tachyons", len(st.tachyons), "| confined by", confined(np.vstack([st.f.X, st.b.X]), charge(np.vstack([st.f.X, st.b.X]), Y), hid))
    for tag, o in (("fermions", st.f), ("scalars", st.b)):
        c = short(content(o, D))
        print("  ", tag, {str(k): v for k, v in c.items()})
    # weights under the whole of the visible group
    vis = [x for n, x in al if np.abs(x @ B.T).max() > 1e-6]
    print("   visible factors", [n for n, x in al if np.abs(x @ B.T).max() > 1e-6], "roots with Y", int((np.abs(st.roots @ Y) > 1e-6).sum()), "their 6Y", sorted(C(np.round(6 * st.roots @ Y).astype(int).tolist()).items()))
    X, m = st.b.X, st.b.m
    ne = zero(X, G)
    r = st.roots[np.abs(st.roots @ Y) > 1e-6]
    br = ne & (np.abs(X @ r.T) > 1e-6).any(1)
    H = np.vstack([x for _, x in hid]) if hid else np.zeros((0, 22))
    three = [x for n, x in hid if n == "A2"]
    print("   breakers", [(st.b.nm[j], st.b.sec[j].tolist(), int(m[j]), "hidden weight", np.round(H @ X[j], 2).tolist(), "sees SU(4)", np.round(vis[-1] @ X[j], 2).tolist()) for j in np.flatnonzero(br)])
    use = ne & (zero(X, np.vstack(three)) if len(three) == 3 else True)
    # unknowns: |phi|^2 of each weight, the anomalous term; the size of the breaker maximised with the total fixed
    Q, br_, tr = X[use], br[use], st.f.m @ st.f.X
    k = int(use.sum())
    print("   neutral scalar weights", int(m[ne].sum()), "usable", int(m[use].sum()), "| anomalous trace", round(float(np.linalg.norm(tr)), 2), "tr along breaker", (X[br] @ tr).round(2).tolist())
    A = np.hstack([Q.T, tr[:, None]])
    for tag, ob in (("breaker on", -np.r_[br_.astype(float), 0]), ("as many as possible", None)):
        if ob is not None:
            z = linprog(ob, A_ub=np.r_[np.ones(k), 0][None], b_ub=[1], A_eq=A, b_eq=np.zeros(22), bounds=[(0, None)] * k + [(None, None)], method="highs")
        else:
            z = linprog(np.r_[np.zeros(k + 1), -np.ones(k)], A_ub=np.hstack([-np.eye(k), np.zeros((k, 1)), np.eye(k)]), b_ub=np.zeros(k), A_eq=np.hstack([A, np.zeros((22, k))]), b_eq=np.zeros(22), bounds=[(0, None)] * k + [(None, None)] + [(0, 1)] * k, method="highs")
        on = Q[z.x[:k] > 1e-7]
        bon = z.x[:k][br_].sum()
        rt = st.roots[(np.abs(st.roots @ on.T) < 1e-7).all(1)] if len(on) else st.roots
        a2 = algebra(rt)
        rk = 22 - (np.linalg.matrix_rank(on, tol=1e-6) if len(on) else 0)
        print("   D = 0,", tag, ": breaker", round(float(bon), 4), "of", round(float(z.x[:k].sum()), 4), "| fields on", len(on), "| unbroken", [n for n, _ in a2], "| U(1) left besides Y", rk - sum(len(x) for _, x in a2) - 1, "| roots with Y left", int((np.abs(rt @ Y) > 1e-6).sum()), "| D along anomalous", round(float(z.x[k]), 5))
    for n, x in hid:                                          # one-loop b = 11/3 C - 2/3 T(Weyl) - 1/3 T(complex scalar), T from weights along one root
        a = x[0] / 2
        f, sc = float((st.f.m * (st.f.X @ a)**2).sum()), float((m * (X @ a)**2).sum())
        ca = {"A1": 2, "A2": 3, "A3": 4, "A4": 5, "D4": 6, "D3": 4}[n]
        print("   hidden", n, "T(fermions)", round(f, 2), "T(scalars)", round(sc, 2), "b with all", round(11 / 3 * ca - 2 / 3 * f - sc / 3, 2), "| without scalars", round(11 / 3 * ca - 2 / 3 * f, 2))


def meet():
    """one loop, one free scale: M_R from asking that the three forces meet with k_Y = 5/3; compared with the string scale 5.27e17 g; nothing else fitted.  Then the same with the string's own fields above M_R"""
    from build_nosusy13 import A0, BSM
    from build_notachyon import distinct
    E = lambda x: 91.2 * np.exp(2 * np.pi * x)                                # noqa: E731
    T = np.vstack([Y, BASE[2] / 2, BASE[0] / 2])
    q = lambda X, m=1: ((X @ T.T)**2 * np.reshape(m, (-1, 1))).sum(0)         # noqa: E731
    fam, hd = np.array([20 / 3, 4, 4]), np.array([1 / 6, 1 / 6, 0])
    a, b = get("28", 759), next(st for key, st, _, _ in distinct() if key[0] == 138)
    for tag, st, brk in (("N759, SU(4) x SU(2) x U(1)", a, np.array([4 / 9, 0, 1 / 6])), ("N138, left-right (breaker added by hand)", b, np.array([1 / 3, 0, 0]))):
        r = st.roots[np.abs(st.roots @ Y) > 1e-6]
        glue = np.array([0, -22 / 3, -11]) - 11 / 3 * q(r)
        allf, alls = 2 / 3 * q(st.f.X, st.f.m), q(st.b.X, st.b.m) / 3
        for what, hi in (("known, one Higgs, breaker", fam + hd + brk), ("known, 2 Higgs doublets, breaker", fam + 2 * hd + brk), ("known, 6 Higgs doublets, breaker", fam + 6 * hd + brk), ("all the fermions of the string", allf + hd + brk), ("every massless field of the string", allf + alls + (brk if st is b else 0))):
            up = glue + hi
            # A0 - BSM x - up z :  a_Y = 5/3 a_2,  a_2 = a_3
            M = np.array([[BSM[0] - 5 / 3 * BSM[1], up[0] - 5 / 3 * up[1]], [BSM[1] - BSM[2], up[1] - up[2]]])
            x, z = np.linalg.solve(M, [A0[0] - 5 / 3 * A0[1], A0[1] - A0[2]])
            al = A0 - BSM * x - up * z
            ok = x > 0 and z > 0 and al[1] > 0
            print(f"{tag} | {what}: b above M_R {up.round(2).tolist()} | " + (f"M_R {E(x):.1e}, meeting {E(x + z):.1e} GeV, 1/a {al[1]:.1f}, string scale there {5.27e17 * (4 * np.pi / al[1])**.5:.1e}" if ok else f"no meeting (ln steps {x:.2f}, {z:.2f}, 1/a {al[1]:.1f})"))
            # M_R from the hypercharge alone with the string scale imposed; what is left for colour
            best = None
            for xr in np.arange(0, 6, .002):
                X = 5.67
                for _ in range(30):
                    c = A0 - BSM * min(xr, X) - up * max(0, X - xr)
                    if c.min() <= 0:
                        break
                    X = np.log(5.27e17 * (4 * np.pi / c[1])**.5 / 91.2) / 2 / np.pi
                if c.min() > 0 and xr < X:
                    d = abs(c[0] - 5 / 3 * c[1])
                    if best is None or d < best[0]:
                        best = d, xr, X, c
            if best:
                d, xr, X, c = best
                print(f"      string scale imposed: best M_R {E(xr):.1e}, scale {E(X):.1e}, 1/a_Y - 5/3 a_2 = {c[0] - 5 / 3 * c[1]:+.1f}, 1/a_2 {c[1]:.1f}, 1/a_3 {c[2]:.1f} (colour off by {c[2] - c[1]:+.1f})")


def top():
    """one copy, y_t = g at the string scale; one loop between it and M_R with the larger group (one Higgs coupling, up and down each with its own Higgs), then the Standard Model at two loops (build_topbottom.low), one light Higgs"""
    from build_nosusy13 import A0, BSM
    from build_topbottom import common, low
    from scipy.optimize import brentq
    X = lambda m: np.log(m / 91.2) / 2 / np.pi                                # noqa: E731
    f = brentq(lambda m: low(m)(np.log(2.7e17))[3] - common(low(m)(np.log(2.7e17))), 150, 230, xtol=.05)
    print(f"Standard Model up to 2.7e17: top {f:.1f}")
    for tag, MR, M, up, ca, cy in (("N138, left-right", 1.3e10, 2.7e17, (0, -3.0, -7.0), (8, 9 / 2), 5), ("N759, SU(4)", 5e11, 2.7e17, (-2.33, -3.0, -10.5), (45 / 4, 9 / 4), 6), ("N759, SU(4), at the meeting point", 3e12, 6.8e14, (-2.33, -3.0, -10.5), (45 / 4, 9 / 4), 6)):
        a = lambda x: A0 - BSM * min(x, X(MR)) - np.array(up) * max(0, x - X(MR))          # noqa: E731
        x, y, n = X(M), 0, 4000
        y = np.sqrt(4 * np.pi / a(x)[1:].mean())
        h = (x - X(MR)) / n
        for _ in range(n):                                                    # d y / d ln mu = y (cy y^2 - 4 pi sum c / a) / 16 pi^2 ; the small abelian terms left out
            y -= 2 * np.pi * h * y * (cy * y * y - 4 * np.pi * (ca[0] / a(x)[2] + ca[1] / a(x)[1])) / 16 / np.pi**2
            x -= h
        m = brentq(lambda m: low(m)(np.log(MR))[3] - y, 120, 240, xtol=.05)
        print(f"{tag}: M_R {MR:.1e}, string {M:.1e}: y_t at M_R {y:.3f}, top {m:.1f} GeV (measured 172.6)")


def why(*idx):
    """block by block: norm and R-parity of the breaker and of the fermions with the same visible charges"""
    cut = ((0, 8), (8, 16), (16, 22))
    for i in idx or ("759", "609", "1401"):
        st = get("28", i)
        r = st.roots[np.abs(st.roots @ Y) > 1e-6]
        for tag, o in (("breaker", st.b), ("fermion", st.f)):
            c = C()
            for j in np.flatnonzero(zero(o.X, G) & (np.abs(o.X @ r.T) > 1e-6).any(1)):
                c[o.nm[j], int(o.s[j]), tuple(round(36 * float((o.X[j][a:b]**2).sum())) for a, b in cut), tuple(round(float(o.raw[j][b] @ st.d[b]) / 144, 3) % 1 for b in range(3))] += int(o.m[j])
            print(i, "d^2 per block", [float(d @ d) / 16 for d in st.d], tag, "(sector, s, 36 x norm per block, parity per block in turns): number", dict(c))


if __name__ == "__main__":
    {"scan": scan, "sum": summary, "hidden": hidden, "group": group, "vac": vac, "dzero": dzero, "old": old, "meet": meet, "top": top, "why": why}[sys.argv[1]](*sys.argv[2:])
