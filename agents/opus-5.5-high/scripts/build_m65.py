# ruff: noqa: E501, E701, E702, E731, E741, N801, N803, N806
r"""build-m65: M65 (content 23 of build-sisters) with every other hidden shift (report build-m65.md)

list : all hidden pairs of shifts in the second E8 for the visible part of M65: level matching, families, joins, hidden forces and their matter
all TWO.pkl : the same count over the whole list of build_onetop.py two: net families against hidden forces
inside      : pairs of forces inside the hidden SU(6): what each keeps without partner
symplectic  : the hidden SU(6) of M65 broken to Sp(6): parities, D = 0, matter without partner
scale       : one hidden force: the largest gravitino at each strength
joint       : points B and C (POINT=su3, late) with other sizes allowed by D = 0: miss of the forces, strength, gravitino, bottom, together
The gravitino is Lambda^3 / M_P^2, an order of magnitude.
Run: OLD=<folder with the old scripts, for joint> PYTHONPATH=<repo>/src:. python build_m65.py <command>
"""
import collections
import json
import pickle
import sys
import time

import build_17 as G
import build_onetop as T
import build_sisters as B
import numpy as np
from build_planefam import R6, ROOTS, V1A, forces, keep, locks, pairs, sep
from scipy.optimize import linprog

C = collections.Counter


def visible():
    """lock and copy 2 of M65, the lock with both representatives (they differ by a lattice vector)"""
    r = json.loads(B.STORE.read_text())["labels"][23]
    LL = [v for v in locks() if sep(v)]
    return r, LL


def hidden_list():
    r, LL = visible(); six, sense, k, j, i0, t0 = r
    P8, P6 = pairs(False), pairs(True); S2 = {bool(six): T.second(bool(six), 2)[0]}
    print("M65 label", r, "; hidden pairs of shifts in the second E8, one per orbit:", len(P8))
    n, rows = C(), []
    for i, h in enumerate(P8):
        for kk in (k, k ^ 1):
            lk = [v for v in LL if sep(v) == sense]
            V1, V2 = [V1A, h[0], S2[True][j][0]], [lk[kk], h[1], S2[True][j][1]]
            a, b, c = (sum(int(x @ y) for x, y in zip(p, q, strict=True)) for p, q in ((V1, V1), (V2, V2), (V1, V2)))
            n["first shift closes"] += a % 216 == 0 and kk == k
            if a % 216 or b % 216 or c % 216: continue
            n["all close"] += 1
            for t in range(3):
                s = T.Two([True, sense, kk, j, i, t], LL, P8, P6, S2); f = s.content(); net = tuple(f[z] - f[B.neg(z)] for z in B.KIND.values())
                lk_ = {bool(s.w1[a_, :2].any()) for a_ in s.links}
                rows.append((i, kk, t, net, len(lk_) == 2, forces(keep(h[0], h[1], ROOTS)), s)); n["strings"] += 1
                n["three families"] += net == (3,) * 5; n["three families and both joins"] += net == (3,) * 5 and len(lk_) == 2
    print(dict(n))
    for i, _k, t, net, j_, f, s in rows:
        h = P8[i]; print("   pair", i, "phase", t, "net", net, "joins", j_, f, "| h1.h1, h2.h2, h1.h2 in 1/9:", [round(float(p @ q) / 36, 2) for p, q in ((h[0], h[0]), (h[1], h[1]), (h[0], h[1]))], "| left by each shift alone", forces(keep(h[0], 0 * h[0], ROOTS)), ",", forces(keep(h[1], 0 * h[1], ROOTS)), "| index, least, ours without partner", [B.loose(s, c) for c in B.comps(s)])
    print("net (Q, u, d, L, e), hidden forces of the second E8:")
    for z, m in sorted(C((x[3], x[4], x[5]) for x in rows).items(), key=lambda q: -q[1]): print("  ", m, z)
    return rows


def everything(path):
    o, P8, P6, c = pickle.load(open(path, "rb")), pairs(False), pairs(True), C()
    f = {True: [forces(keep(*h, ROOTS)) for h in P8], False: [forces(keep(*h, R6)) for h in P6]}
    for r in o:
        if len({abs(x) for x in r[6]}) == 1 and r[7][0] and r[7][1]: c["E6" if r[0] else "second E8", abs(r[6][0]), f[r[0]][r[4]]] += 1
    print("strings", len(o), "; both joins and as many Q, u, d, L, e: copy 2 in, net families, hidden block")
    for k, m in sorted(c.items()): print("  ", *k, ":", m)


def inside():
    """SU(6) with 6 x 15 and 12 x 6bar neutral to ours.  T of the matter that has no partner, T of all of it less what the broken bosons eat, C"""
    # weights of the 6 under a pair of forces given as two traceless sets of commuting charges; symplectic ones pair i with i'
    six = {"SU(3) x SU(3)": ([3, 3], "uu"), "SU(4) x SU(2)": ([4, 2], "uu"), "SU(3) x SU(2)": ([3, 2, 1], "uu"), "SU(2) x SU(2)": ([2, 2, 1, 1], "uu"), "Sp(4) x SU(2)": ([4, 2], "su"), "Sp(6)": ([6], "s")}
    for nm, (cut, kind) in six.items():
        blocks = []
        for i, d in enumerate(cut): blocks += [(i, a, d) for a in range(d)]
        cen = list(range(len(kind)))

        def lab(vec, cen=cen, blocks=blocks, kind=kind):  # charges modulo what each unbroken force does not see: trace of each block
            out = []
            for i in cen:
                w = [vec[j] for j, b in enumerate(blocks) if b[0] == i]
                if kind[i] == "s": out.append(tuple(w[2 * a] - w[2 * a + 1] for a in range(len(w) // 2)))
                else: m = sum(w) / len(w); out.append(tuple(round(x - m, 3) for x in w))
            return tuple(out)
        net = C()
        for a in range(6):
            v = [0] * 6; v[a] = -1; net[lab(v)] += 12
            for b in range(a): v = [0] * 6; v[a] = v[b] = 1; net[lab(v)] += 6
        tot, lone = [], []
        for i in cen:
            q = lambda z, i=i, kind=kind: z[i][0] if kind[i] == "s" else z[i][0] - z[i][1]
            tot.append(sum(m * q(z) ** 2 for z, m in net.items()) / 4)
            lone.append(sum(max(0, m - net[tuple(tuple(-x for x in y) for y in z)]) * q(z) ** 2 for z, m in net.items()) / 4)
        cc = [cut[i] / 2 + 1 if kind[i] == "s" else cut[i] for i in cen]
        print("  ", nm, "| C", cc, "| T of all", tot, "| T without partner", lone, "| T per C after the eaten part", [round((t - 6 + c) / c, 2) for t, c in zip(tot, cc, strict=True)], "| b when the rest is heavy", [3 * c - x for c, x in zip(cc, lone, strict=True)])


def grav(x, c, P=1.0):
    """Lambda^3 / M_P^2 with 1/alpha of ours = x (two copies), one copy hidden"""
    return P * G.scale(x)[1] ** 3 * np.exp(-np.pi * x / c) / B.MP**2


def symplectic():
    """hidden SU(6) of M65 broken by 15s to Sp(6): parities, D = 0 for the U(1)s"""
    v = B.make(23, 3); s = v.s; K6 = B.comps(s)[0]; R = v.f.roots[K6]; Q5 = np.linalg.svd(R)[2][:5]; H, n3, _g = B.good(v)
    # simple chain of SU(6) and the six weights e_a
    ch = [0]
    while len(ch) < 5: ch.append(next(i for i in range(len(R)) if abs(R[i] @ R[ch[-1]] + 1) < 1e-6 and all(abs(R[i] @ R[x]) < 1e-6 for x in ch[:-1])))
    al = R[ch]; e = np.linalg.lstsq(al @ Q5.T, np.eye(5), rcond=None)[0].T @ Q5   # fundamental weights
    wt = [e[0]] + [e[i] - e[i - 1] for i in range(1, 5)] + [-e[4]]
    pr = v.X @ Q5.T @ Q5; free = v.X - pr; key = lambda x: tuple((np.round(x, 3) + 0.0).tolist())
    one = {}
    for a in range(6): one[key(wt[a])] = (1, (a,)); one[key(-wt[a])] = (-1, (a,))
    for a in range(6):
        for b in range(a): one[key(wt[a] + wt[b])] = (2, (a, b)); one[key(-wt[a] - wt[b])] = (-2, (a, b))
    kind = [one.get(key(x)) for x in pr]; kinds = C(k[0] for k in kind if k)
    # keep the orientation in which the two-index matter is 15
    two = 2 if kinds[2] else -2; sgl = np.linalg.norm(pr, axis=1) < 1e-6; print("weights", dict(kinds))
    def flat(P):
        su = np.zeros(len(P), bool)
        for _ in range(12):
            r = linprog(np.where(su, 0, -1.0), A_eq=P.T, b_eq=np.zeros(22), bounds=[(0, 1)] * len(P)); new = (r.x > 1e-7) & ~su
            if not new.any(): break
            su |= new
        return su
    raw = np.array([np.round(np.linalg.lstsq(v.f.X, v.f.raw.astype(float), rcond=None)[0].T @ r).astype(int) for r in al]); bits = [int("".join(map(str, x)), 2) for x in G.coords(G.lattice_basis(v.f.raw), raw) % 2]
    reps = [i for i, k in enumerate(kind) if k and v.neu[i] and k in ((two, (1, 0)), (-two // 2, (0,)))]
    t15 = [i for i in reps if abs(kind[i][0]) == 2]; t6 = [i for i in reps if abs(kind[i][0]) == 1]
    for nm, N in (("singlets and 15s", np.nonzero(v.neu & sgl)[0].tolist() + t15), ("singlets, 15s and 6bars (one component each, U(1) charges only)", np.nonzero(v.neu & sgl)[0].tolist() + t15 + t6)):
        su = flat(free[N]); print("no parity asked,", nm, "on: extra U(1)s left by D = 0", 13 - np.linalg.matrix_rank(free[N][su], tol=1e-7))
    out, seen, ex = C(), {}, {}
    H0 = np.array([0], dtype=np.int64)
    for q in v.ns: H0 = np.concatenate([H0, H0 ^ q])
    sg = [np.array([int(m) * ((tuple(w) == tuple(v.o * x for x in z)) - (tuple(w) == tuple(-v.o * x for x in z))) for w, m in zip(s.w.tolist(), v.f.m, strict=True)]) for z in B.KIND.values()]
    lk = [(a, v.f.nm[a] + ("c" if s.w1[a, :2].any() else "w")) for a in s.links]
    for h in H0.tolist():
        p0 = G.par(v.bits & h)
        if any((g * p0).sum() != 3 or (g * (1 - p0)).sum() for g in sg): continue
        ev = {l for a, l in lk if p0[a] == 0}
        if len({x[-1] for x in ev}) < 2: continue
        B.setp(v, h); sa = [0]
        for b in bits: sa.append((sa[-1] + bin(b & h).count("1")) % 2)
        pp = {i: (int(v.p[i]) + sum(sa[a] for a in kind[i][1])) % 2 for i in reps}
        on15 = [i for i in t15 if pp[i] == 0]; n6 = C(pp[i] for i in t6); lone = sum(x % 2 for x in n6.values())
        E = np.nonzero(v.neu & (v.p == 0) & sgl)[0].tolist(); k6 = (tuple(E), tuple(on15), lone)
        if k6 not in seen:
            N = E + on15; su = flat(free[N]); left = 17 - np.linalg.matrix_rank(free[N][su], tol=1e-7) if su.any() else 17
            seen[k6] = (bool(su[len(E):].any()), int(left) - 4)
        q = seen[k6]; z = (len(ev), "15s even/odd", len(on15), len(t15) - len(on15), "6bars", tuple(sorted(n6.values())), "6bar without partner", lone, "a 15 can be on", q[0], "extra U(1)s left", q[1]); out[z] += 1; ex.setdefault(z, h)
    for z, m in sorted(out.items(), key=lambda x: -x[1]): print("  ", m, "parities: joins", *z, "; one:", ex[z])


def scale():
    for c in (2, 3, 4, 6):
        print("  C", c, "largest gravitino (GeV) at our 1/alpha", {x: f"{grav(x, c):.0e}" for x in (16, 18, 20, 21, 22, 23, 24)}, "; 1e8 GeV needs 1/alpha below", round(float(np.interp(-8, -np.log10([grav(x, c) for x in np.arange(5, 90, 0.1)]), np.arange(5, 90, 0.1))), 1), "; reduction left at 21:", f"{grav(21, c) / 1e8:.0e}")


def joint(ms="1e8"):
    t0, ms, v = time.time(), float(ms), B.stored(); s = B.Masses(v); O = v.on; A, k = B.eqs(v), len(O); lst = lambda *a: G.least(v, O, a, tl=1.5)[1]
    (a_, b_), = B.hsect(v).values(); hid = [(i, j, [O.index(z) for z in m]) for i, p in enumerate(a_) for j, r in enumerate(b_) if (m := lst(p, r))]
    D, U = G.sel(v, (0, 0, 1, -3), 0), [b for b in G.sel(v, (0, 0, -1, 3), 0) if b != v.t[2]]; dob = [(i, j, [O.index(z) for z in m]) for i, p in enumerate(D) for j, r in enumerate(U) if (m := lst(p, r))]
    q = next(i for i, a in enumerate(D) if v.lab(a).split(":")[1] == v.lab(v.t[2]).split(":")[1]); co = np.random.default_rng(3); ch, cd = (co.uniform(0.6, 1.4, len(z)) * co.choice([-1, 1], len(z)) for z in (hid, dob))
    pts = [("stored", v.x**2)]
    for a in range(k):
        for sg in (1, -1):
            c = np.zeros(k); c[a] = -sg; r = linprog(c, A_eq=A, b_eq=np.zeros(len(A)), bounds=(0.03, 1))
            x = r.x / r.x.max() + v.x**2; pts.append((f"{v.lab(O[a])} {'up' if sg > 0 else 'down'}", x / x.max()))
    seen, out = set(), []
    for nm, x in pts:
        if (key := tuple(np.round(x, 3))) in seen: continue
        seen.add(key); mi, top, X, _ = s.meet(np.sqrt(x), ms, tops=np.arange(0.2, 0.56, 0.04)); S, (g, M) = np.sqrt(x) * top, G.scale(X)
        Mh, Md = np.zeros((len(a_), len(b_))), np.zeros((len(D), len(U)))
        for (i, j, m), z in zip(hid, ch, strict=True): Mh[i, j] = z * g * B.MP * np.prod(S[m]) * 3.5 ** (len(m) - 1)
        for (i, j, m), z in zip(dob, cd, strict=True): Md[i, j] = z * np.prod(S[m]) * 3.5 ** (len(m) - 1)
        sv = np.linalg.svd(Mh, compute_uv=False); N = v.kr + 1; P = np.prod(np.clip(sv / M, None, 1)) ** (1 / N)
        out.append((mi, X, grav(X, N), grav(X, N, P), abs(float(np.linalg.svd(Md.T)[2][-1][q])), top, nm))
    print(f"superpartners {ms:.0e}; {len(out)} sets of sizes; seconds {time.time() - t0:.0f}; miss each way, 1/alpha, largest gravitino, gravitino with the masses found, share of the first-order bottom, largest value")
    for r in sorted(out, key=lambda z: -z[2]): print("   {:.2f}  {:.1f}  {:.0e}  {:.0e}  {:.3f}  {:.2f}  {}".format(*r))
    for nm, f in (("forces within 1.2", lambda r: r[0] <= 1.2), ("1e8 GeV below the ceiling", lambda r: r[2] >= 1e8), ("both", lambda r: r[0] <= 1.2 and r[2] >= 1e8), ("gravitino found at least 1e8", lambda r: r[3] >= 1e8), ("bottom share below 0.02", lambda r: r[4] <= 0.02), ("forces and bottom", lambda r: r[0] <= 1.2 and r[4] <= 0.02)): print("  ", nm, sum(map(f, out)))


if __name__ == "__main__":
    c = sys.argv[1]; print("==", *sys.argv[1:], flush=True)
    dict(list=hidden_list, all=everything, inside=inside, symplectic=symplectic, scale=scale, joint=joint)[c](*sys.argv[2:])
