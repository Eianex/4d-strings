# ruff: noqa: E501, E741, B023
r"""build-lr10: strings without superpartners and without tachyon whose right-handed weak force CAN break  (report build-lr10.md)

Same lattice as build_notachyon (E8 + E8 + E6*, two order-three shifts, s = (-1)^F exp 2 pi i d.p), first block with our forces and SU(2)_R.  The breaker is a scalar when the hidden vector of norm 2/3 of
the class t has the parity of a half turn; the same vectors with the other parity give one more family each.

room            : hidden vectors of norm 2/3 by parity against the depth of the shallowest door (why build_n138 found none); writes keep.pkl
where           : sectors of those vectors in the strings of build_notachyon
spectra S SEC   : every combination with breakers only (no extra family) whose shallowest door is at the norm of the tachyon, 60/36; three phases (writes lr10.pkl)
group           : contents of the clean, tachyon-free, breakable spectra
phases          : phase of the vectors of norm 5/3 in the three doors against tachyons and families
look I          : one of them in full (build_n138.vac), D = 0, forces
flat            : D = 0 with the breaker on for all
forces I        : one loop, M_R the only free scale
energy I        : one-loop vacuum energy (build_lr10_energy)
save FILE       : the 23 contents
Run: NOSUSY13=<scratch> PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_lr10.py <command>
"""
import collections
import json
import pickle
import sys
import time

import build_n138 as N
import numpy as np
from build_n138 import CLEAN, SCR, B, D, Y, algebra, breaker, content, net, zero
from build_nosusytop import NoSusy, block, classes, sector
from build_planefam import ROOTS, SM, V1A, fix, forces, keep, locks, sep

C = collections.Counter


def class_t(v1, d, six):
    """vectors of the class t of one block up to norm 24/36: (36 x norm, parity x 72)"""
    P, _ = block(tuple((2 * v1).tolist()), six, 24)
    return C(zip((36 * (P**2).sum(1) // 108**2).tolist(), (P @ d).tolist(), strict=True))


def room():
    from build_notachyon import deep, rparity, tables
    T, H1, L, Q = tables(), rparity(), {}, {}
    for v in locks()[::2]:
        for d in H1:
            m = tuple(deep(V1A, v, d[None], False)[0].tolist())
            L.setdefault((sep(v), forces(keep(V1A, v, ROOTS)), m, int(v @ v) % 216), (v, d))
    for six in (False, True):
        Q[six] = []
        for v1, v2 in T[six][0]:
            c = classes(v1, v2, six)
            m = deep(v1, v2, np.array([d for d, _ in c]), six)
            Q[six] += [(x, (int(v1 @ v1), int(v2 @ v2), int(v1 @ v2)), y, class_t(v1, d, six), v1, v2, d) for (d, x), y in zip(c, m, strict=True)]
    S6, X6, M6 = (np.array([b[i] for b in Q[True]]) for i in (1, 0, 2))
    for key, (v, d) in L.items():
        if key[0] != 1:
            continue
        s1, res, kp = np.array([V1A @ V1A, v @ v, V1A @ v]), collections.defaultdict(C), []
        for i2, (x2, sq, y2, t2, *_) in enumerate(Q[False]):
            t = X6 + x2 + float(d @ d) / 16
            ok = (((S6 + np.array(sq) + s1) % [216, 216, 108]) == 0).all(1) & (t >= 2) & (np.abs(t - np.round(t)) < 1e-9)
            for k in np.flatnonzero(ok):
                h = C()
                for (a, x), i in t2.items():
                    for (b, z), j in Q[True][k][3].items():
                        if a + b == 24:
                            h[(x + z) // 72 % 2] += i * j
                q = min(int(q) for q in M6[k] + y2 + np.array(key[2]))
                res[h[1], h[0]][q] += 1
                if h[1] and not h[0]:
                    kp.append((i2, int(k), h[1], q))
        P, _ = block(tuple((2 * V1A).tolist()), False, 48)
        P = P[((P @ SM.T) == 0).all(1)]
        print("##", key[1:3], "; visible neutral vectors of the class t (36 x norm, parity)", dict(C((int(36 * (p @ p) // 108**2), int(p @ d) // 72 % 2) for p in P)))
        for h, c in sorted(res.items()):
            print("   hidden vectors of norm 2/3: scalar", h[0], "fermion", h[1], "| depth of the shallowest door", dict(sorted(c.items(), reverse=True)[:5]), flush=True)
        if key[2][0] == 20:
            pickle.dump((v, d, [b[4:] for b in Q[False]], [b[4:] for b in Q[True]], [k for k in kp if k[3] == 60]), open(SCR / "keep.pkl", "wb"))


def where():
    """strings of build_notachyon with SU(2)_R (rule.pkl): neutral vectors with right-handed weak charge in the sectors t, w, wt, wtt, (scalar, fermion)"""
    from build_notachyon import build
    out, P8, P6 = pickle.load(open(SCR / "rule.pkl", "rb"))
    c = C()
    for o in out:
        if o[0][0] == 1 and o[0][2][0] == 20:
            st, row = build(o, P8, P6, 0), []
            r = st.roots[np.abs(st.roots @ Y) > 1e-6]
            for a, b in ((1, 0), (0, 1), (1, 1), (2, 1)):
                P, _ = sector([a * st.V1[k] + b * st.V2[k] for k in range(3)], [0 * v for v in st.V1], st.V1, st.V2)
                X = st.charges(P)
                on = zero(X, np.vstack([B, Y])) & (np.abs(X @ r.T) > 1e-6).any(1) if len(P) else np.zeros(0, bool)
                p = sum(P[:, k] @ st.d[k] for k in range(3)) // 72 % 2
                row.append((int((on & (p == 0)).sum()), int((on & (p == 1)).sum())))
            clean = sum(net(content((st if t == 0 else build(o, P8, P6, t)).f, D)) == CLEAN for t in range(3))
            c[tuple(row), "clean phases", clean] += 1
    for k, x in sorted(c.items(), key=str):
        print("  ", x, *k)


def load():
    if not hasattr(load, "x"):
        load.x = pickle.load(open(SCR / "keep.pkl", "rb"))
    return load.x


def make(i, tor):
    v, d, B2, B6, kp = load()
    a, b, *_ = kp[i]
    V1 = [V1A, B2[a][0], B6[b][0]]
    return NoSusy(V1, fix(V1, [v, B2[a][1], B6[b][1]]), tor, [d, B2[a][2], B6[b][2]])


def spectra(start="0", seconds="95"):
    t0, i, n = time.time(), int(start), len(load()[4])
    res = pickle.load(open(SCR / "lr10.pkl", "rb")) if i else {}
    while i < n and time.time() - t0 < float(seconds):
        for tor in range(3):
            st = make(i, tor)
            assert st.anomaly()[0] < 1e-9
            res[i, tor] = len(st.tachyons), net(content(st.f, D)), breaker(st)
        i += 1
    pickle.dump(res, open(SCR / "lr10.pkl", "wb"))
    print("done", i, "of", n, "; (tachyons 0, three clean families, breaks): number", dict(C((r[0] == 0, r[1] == CLEAN, r[2][1]) for r in res.values())))
    print("   three clean families by number of tachyons", dict(sorted(C(r[0] for r in res.values() if r[1] == CLEAN).items())), "; by phase", dict(C(k[1] for k, r in res.items() if r[1] == CLEAN)))


def good():
    return [k for k, r in pickle.load(open(SCR / "lr10.pkl", "rb")).items() if r[0] == 0 and r[1] == CLEAN and r[2][1]]


def contents():
    seen = {}
    for k in good():
        st = make(*k)
        seen.setdefault((st.name(), tuple(sorted(content(st.f, D).items())), tuple(sorted(content(st.b, D).items()))), []).append(k)
    return list(seen.values())


def group():
    from build_nosusy13 import confined
    from build_nosusytop import tops
    from build_notachyon import charge
    L = contents()
    print("spectra", sum(map(len, L)), "contents", len(L))
    for v in L:
        st = make(*v[0])
        hid = [(n, x) for n, x in algebra(st.roots) if np.abs(x @ B.T).max() < 1e-6 and np.abs(x @ Y).max() < 1e-6]
        P = np.vstack([st.f.X, st.b.X])
        print(v[0], "x", len(v), st.name(), "| breakers", breaker(st)[0], "| confined by", confined(P, charge(P, Y), hid), "| first-order masses", dict(tops(st, D)), flush=True)


def phases():
    """phase of the norm 5/3 vectors in the doors w, wt, wtt, for the phase 0 of the string"""
    res, c = pickle.load(open(SCR / "lr10.pkl", "rb")), C()
    for i in sorted({k[0] for k, r in res.items() if r[1] == CLEAN})[::4]:
        st, has = make(i, 0), 0
        for a in range(3):
            g = [st.V2[b] + a * st.V1[b] for b in range(3)]
            P, _ = sector(g, st.d, st.V1, st.V2, 60)
            S = sum(P[:, b] @ st.V1[b] for b in range(3)) - 3 * sum(int(x @ y) for x, y in zip(g, st.V1, strict=True))
            has += int((S // 162 % 3 == 0).sum())
        assert has == res[i, 0][0]
        c["phase 0 empty" if not has else "phase 0 taken", "tachyons with the three phases", tuple(res[i, t][0] for t in range(3)), "clean", tuple(res[i, t][1] == CLEAN for t in range(3))] += 1
    print("one in four of the clean ones:")
    for k, x in c.most_common(12):
        print("  ", x, *k)


def look(i="153", tor="0"):
    N.get = lambda *a: make(int(i), int(tor))
    N.vac(i, tor)


def flat():
    print("(largest share of the breaker with D = 0, one-loop term can be cancelled): number", dict(C(N.flat(make(*k)) for k in good())))


def run(i="153", tor="0"):
    """as build_n138.meet, with the content of the string"""
    from build_nosusy13 import A0, BSM
    st = make(int(i), int(tor))
    U = np.vstack([Y, SM[2] @ np.eye(8, 22) / 2, SM[0] @ np.eye(8, 22) / 2])
    q = lambda X, m=1: ((X @ U.T)**2 * np.reshape(m, (-1, 1))).sum(0)         # noqa: E731
    r = st.roots[np.abs(st.roots @ Y) > 1e-6]
    X = st.b.X
    br = zero(X, np.vstack([B, Y])) & (np.abs(X @ r.T) > 1e-6).any(1)
    glue = np.array([0, -22 / 3, -11]) - 11 / 3 * q(r)
    fam, hd, one = np.array([20 / 3, 4, 4]), np.array([1 / 6, 1 / 6, 0]), np.array([1 / 3, 0, 0])
    allf, alls = 2 / 3 * q(st.f.X, st.f.m), q(X, st.b.m) / 3
    print("breakers", int(st.b.m[br].sum()))
    for what, hi in (("known, one Higgs, one breaker", fam + hd + one), ("known, one bidoublet, one breaker", fam + 2 * hd + one), ("known, three bidoublets, all breakers", fam + 6 * hd + st.b.m[br].sum() * one), ("all the fermions", allf + hd + one), ("every massless field", allf + alls)):
        up = glue + hi
        M = np.array([[BSM[0] - 5 / 3 * BSM[1], up[0] - 5 / 3 * up[1]], [BSM[1] - BSM[2], up[1] - up[2]]])
        x, z = np.linalg.solve(M, [A0[0] - 5 / 3 * A0[1], A0[1] - A0[2]])
        print(f"{what}: M_R {91.2 * np.exp(2 * np.pi * x):.1e}, the three meet at {91.2 * np.exp(2 * np.pi * (x + z)):.1e} GeV, 1/a {(A0 - BSM * x - up * z)[1]:.1f}")
        best = (9e9,)
        for xr in np.arange(0, 6, .002):
            s = 5.67
            for _ in range(30):
                c = A0 - BSM * min(xr, s) - up * max(0, s - xr)
                if c.min() <= 0:
                    break
                s = np.log(5.27e17 * (4 * np.pi / c[1])**.5 / 91.2) / 2 / np.pi
            if c.min() > 0 and xr < s and abs(c[0] - 5 / 3 * c[1]) < best[0]:
                best = abs(c[0] - 5 / 3 * c[1]), xr, s, c
        if len(best) > 1:
            _, xr, s, c = best
            print(f"      string scale imposed: M_R {91.2 * np.exp(2 * np.pi * xr):.1e}, scale {91.2 * np.exp(2 * np.pi * s):.1e}, 1/a_Y - 5/3 a_2 {c[0] - 5 / 3 * c[1]:+.1f}, 1/a_2 {c[1]:.1f}, colour off by {c[2] - c[1]:+.1f}")


def energy(i="153"):
    from build_lr10_energy import Energy, e
    st = make(int(i), 0)
    E, t = Energy(st), (1, 0, 0)
    bad = E.constants({(t, (0, 1, 1)): e(2 / 3), (t, (0, 2, 1)): e(2 / 3)})
    z = .31 + .95j
    print("pairs", len(E.c), "; largest disagreement of the constants", f"{bad:.0e}", "; Z(-1/tau)|tau|^2 / Z(tau)", np.round(E.Z(np.array([-1 / z]))[0] * abs(z)**2 / E.Z(np.array([z]))[0], 6))
    print("massless bosons - fermions: counted", E.n, "; from Z at tau_2 = 2, 3, 4", [round(float(E.low(y)[0].real), 1) for y in (2., 3., 4.)])
    print("V / M_s^4, massless part alone:", [round(float(x), 4) for x in E.value()], "; other nodes", round(float(E.value(9, 20, 3.8)[0]), 4))
    for q in (1, 2):
        E.constants({(t, (0, 1, 1)): e((2 + q) / 3), (t, (0, 2, 1)): e((2 - q) / 3)})
        print("the other phase", q, ": Z at tau_2 = 3", round(float(E.low(3.)[0].real)), "(grows: tachyons,", len(make(int(i), q).tachyons), ")")


def save(out):
    rows = []
    for v in contents():
        st = make(*v[0])
        rows.append({"number": v[0], "copies": len(v), "group": st.name(), "V1_18": [x.tolist() for x in st.V1], "V2_18": [x.tolist() for x in st.V2], "d_quarters": [x.tolist() for x in st.d]})
    json.dump(rows, open(out, "w"))


if __name__ == "__main__":
    {"room": room, "where": where, "spectra": spectra, "group": group, "phases": phases, "look": look, "flat": flat, "forces": run, "energy": energy, "save": save}[sys.argv[1]](*sys.argv[2:])
