# ruff: noqa: E501, E731, E741, N803, N806
"""build-coloursafe: the one-loop mass^2 of a scalar at the origin as four pieces, and the strings in which nothing with our charges is negative (report build-coloursafe.md)

Units g^2 M_s^2 / 48 pi^2, counting rule of build_choose.py.  Needs local/onetest/other (build_onetest12, build_dtsplit, build_choose, build_noright, build_topgap) and the lists local/nolock/good*.pkl

    four(Q, fermions, i) -> (forces, products, trace, division)     Q = Rule of the string, fermions = s.out["f"], i = a scalar of Q
Example: s, p = string("4:1"); Q = Rule(s); four(Q, s.out["f"], i)

table K:NUM ...     : every ordinary scalar multiplet that feels our forces, or is neutral, by pieces
fields K:NUM ...    : multiplets of the scalars, ordinary and of the division, by forces
close K:NUM,K:NUM   : who turns on first, closed
chain K:NUM ...     : what the neutral fields with D = 0 leave of the force that holds colour
file FIRST STEP SEC : all the strings on file with the lock: the worst coloured, weak and electric scalar, by pieces; to local/safe/
"""
import collections
import pickle
import sys
import time

import numpy as np

sys.path.append("local/onetest/other")
C = collections.Counter
NAMES = "forces", "products", "trace", "division"


class Pairs:
    """fermion pairs that a scalar joins: with a lost gaugino, ordinary, of the other half"""
    def __init__(self, f):
        pf, rf, sf = f
        self.w, self.r, self.odd = np.round(72 * pf).astype(int), rf, sf[:, 2] == 1
        self.at = {tuple(a) + tuple(b): k for k, (a, b) in enumerate(zip(self.w.tolist(), rf.tolist(), strict=True))}
        self.lost = (rf[:, :6] == 0).all(1) & (rf[:, 6:] == rf[:, 6:7]).all(1) & (sf[:, 0] == 0)

    def count(self, w, r):
        g = y = o = 0
        for s in (1, -1):
            W, R = (s * w - self.w).tolist(), (s * r - self.r).tolist()
            for a, (x, z) in enumerate(zip(W, R, strict=True)):
                b = self.at.get(tuple(x) + tuple(z))
                if b is not None and b > a:
                    if self.odd[a]:
                        o += 1
                    elif self.lost[a] or self.lost[b]:
                        g += 1
                    else:
                        y += 1
        return g, y, o


def four(Q, fermions, i, P=None):
    P = P or Pairs(fermions)
    g, y, odd = P.count(Q.w[i], Q.r[i])
    o = np.flatnonzero(Q.hand == (Q.hand[i] or 6))
    a, z = Q.scalars(i)
    tr = float((Q.p[o] @ Q.p[i]).sum() / 2)
    return 2. * Q.C[i] - 2 * g, float(Q.N[i, o].sum()) - 2 * y, tr, float(z) - 2 * odd


def string(nm):
    from build_noright import where
    return where(nm)


def name(L, blind):
    c, w, e = L[:, :2].any(), L[:, 3].any(), L[:, 2].any()
    a = "colour+weak" if c and w else "colour" if c else "weak" if w else "electric" if e else "neutral"
    return a if blind else a + "*"                                            # * feels the hidden SU(8)


def feels(s, v):
    """highest labels of the multiplet with weights v under each simple force it feels"""
    out = []
    for n, r, w in s.G:
        l = np.round(v @ r.T).astype(int)
        t = l[(l >= 0).all(1)]
        if l.any():
            out.append(f"{n}@{w}[" + "".join(map(str, max(t.tolist(), key=sum))) + "]")
    return " ".join(out)


def fields(*names):
    """ordinary scalars, scalars of the division and fermions by forces and electric content; * neutral component"""
    from build_choose import Rule
    from scipy.sparse.csgraph import connected_components
    for nm in names:
        s, p = string(nm)
        Q, S = Rule(s), np.array(p.S)
        comp = connected_components(Q.root)[1]
        print("STRING", nm, "+".join(f"{n}@{w}" for n, _, w in s.G))
        for h, what in ((6, "ordinary"), (0, "division")):
            c = C()
            for k in sorted({comp[i] for i in np.flatnonzero(Q.hand == h)}):
                v = np.flatnonzero(comp == k)
                L = np.round(2 * Q.p[v] @ S.T).astype(int)
                c[feels(s, Q.p[v]), len(v), "holds a neutral one" if (L == 0).all(1).any() else "", round(Q.mass(v[0])[0] * 48 * np.pi**2, 2)] += 1
            for a, b in sorted(c.items()):
                print("   ", what, b, *a, flush=True)


def rows(s, p):
    from build_choose import Rule
    from scipy.sparse.csgraph import connected_components
    Q = Rule(s)
    comp, P, out, done = connected_components(Q.root)[1], Pairs(s.out["f"]), [], set()
    H, S = np.vstack([r for _, r, w in s.G if w == 2]), np.array(p.S)
    # electric charge: part of S[2] across colour and weak
    a, b, x, c = S
    y = x - (x @ a) * (2 * a + b) / 3 - (x @ b) * (a + 2 * b) / 3 - (x @ c) * c / 2
    for i in np.flatnonzero(Q.hand == 6):
        if comp[i] in done:
            continue
        done.add(comp[i])
        v = np.flatnonzero(comp == comp[i])
        L = np.round(2 * Q.p[v] @ S.T).astype(int)
        L[:, 2] = np.round(6 * Q.p[v] @ y / (y @ y) * (y @ y)).astype(int)
        d = four(Q, s.out["f"], i, P)
        out.append((name(L, np.abs(Q.p[v] @ H.T).max() < 1e-6), len(v), bool((L == 0).all(1).any()), int(Q.sec[i][0]), *[round(t, 2) + 0. for t in d], round(sum(d), 2) + 0.))
        assert abs(sum(d) - Q.mass(i)[0] * 48 * np.pi**2) < 1e-2
    return out


def table(*names):
    for nm in names:
        s, p = string(nm)
        print("STRING", nm, "+".join(f"{n}@{w}" for n, _, w in s.G), "| kind (* = feels SU(8)), size, holds a neutral component, box | forces, products, trace, division | total")
        for k, v in sorted(C(rows(s, p)).items(), key=lambda t: (t[0][0], t[0][-1])):
            print("   ", v, *k[:4], "|", *k[4:8], "|", k[8], flush=True)


def close(names, limit="20", kinds="neutral,ours"):
    """who turns on first, closed by an integer program (that of build_thirteen.py close, without the numeric potential): shares u >= 0, sum 1, all charges zero, no two fields of a product of three or joined by a root; "ours": at least a fifth with colour, weak or electric charge"""
    from build_choose import Rule
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csr_matrix, eye, hstack
    from scipy.sparse.csgraph import connected_components
    out = {}
    for nm in names.split(","):
        s, p = string(nm)
        Q, S = Rule(s), np.array(p.S)
        o = np.flatnonzero(Q.hand == 6)
        comp, m = connected_components(Q.root)[1], {}
        for i in o:
            if comp[i] not in m:
                m[comp[i]] = Q.mass(i)[0] * 48 * np.pi**2
        mu, n = np.array([m[comp[i]] for i in o]), len(o)
        H = np.vstack([r for _, r, w in s.G if w == 2])
        ours, hid = np.round(2 * Q.p[o] @ S.T).astype(int).any(1), np.abs(Q.p[o] @ H.T).max(1) > 1e-6
        I, J = np.nonzero(np.triu((Q.N[np.ix_(o, o)] > 0) | Q.root[np.ix_(o, o)], 1))
        q = np.arange(len(I))
        E = csr_matrix((np.ones(2 * len(I)), (np.r_[q, q], np.r_[I, J])), (len(I), n))
        _, sv, vt = np.linalg.svd(Q.p[o], full_matrices=False)
        P = (Q.p[o] @ vt[:(sv > 1e-8).sum()].T).T
        single = {a: round(float(mu[b].min()), 1) if b.any() else None for a, b in (("neutral", ~ours & ~hid), ("hidden", ~ours & hid), ("ours", ours))}
        line = [f"single least {single}"]
        for w in kinds.split(","):
            up = np.ones(2 * n)
            if w == "neutral":
                up[:n][ours] = 0
            con = [LinearConstraint(hstack([csr_matrix(P), csr_matrix(P.shape)]), 0, 0), LinearConstraint(np.r_[np.ones(n), np.zeros(n)][None], 1, 1), LinearConstraint(hstack([eye(n), -eye(n)]), -np.inf, 0), LinearConstraint(hstack([csr_matrix(E.shape), E]), -np.inf, 1)]
            if w == "ours":
                con.append(LinearConstraint(np.r_[ours.astype(float), np.zeros(n)][None], .2, np.inf))
            r = milp(np.r_[mu, np.zeros(n)], constraints=con, integrality=np.r_[np.zeros(n), np.ones(n)], bounds=Bounds(0, up), options=dict(time_limit=float(limit)))
            line.append(f"{w} none (status {r.status}: 2 none exists, 1 clock)" if r.x is None else f"{w} {r.fun:.2f}" + (f" (bound {r.mip_dual_bound:.2f})" if r.fun - r.mip_dual_bound > .01 else "") + f" {[(round(float(mu[i]), 1), round(float(r.x[i]), 2), 'ours' if ours[i] else 'SU(8)' if hid[i] else 'neutral') for i in np.flatnonzero(r.x[:n] > 1e-6)]}")
        out[nm] = line
        print(nm, *line, sep=" | ", flush=True)
    return out


def chain(*names):
    """which neutral ordinary fields can be on with D = 0 (each complex field once; linear, no F asked), and what they leave of the force that holds colour and of our block; least masses of the neutral fields that feel that force, ordinary and of the division (these not put in D)"""
    from build_choose import Rule
    from nosusy_z3_class import algebra
    from scipy.optimize import linprog
    for nm in names:
        s, p = string(nm)
        Q, S, H = Rule(s), np.array(p.S), np.vstack([r for _, r, w in s.G if w == 2])
        hold = next(r for _, r, _ in s.G if (np.abs(S[:2] @ r.T) > 1e-6).any())
        al = s.roots[np.abs(s.roots - s.roots @ np.linalg.pinv(hold) @ hold).max(1) < 1e-6]
        zero = (np.abs(Q.p @ S.T).max(1) < 1e-6) & (np.abs(Q.p @ H.T).max(1) < 1e-6)
        brk = np.abs(Q.p @ al.T).max(1) > 1e-6
        least = [min((round(Q.mass(i)[0] * 48 * np.pi**2, 1) for i in np.flatnonzero(zero & brk & (Q.hand == h))), default=None) for h in (6, 0)]
        block = s.roots[np.abs(s.roots[:, 12:]).max(1) < 1e-6]
        P = Q.p[zero & (Q.hand == 6)]
        m = len(P)
        r = linprog(np.r_[np.zeros(m), -np.ones(m)], A_ub=np.hstack([-np.eye(m), np.eye(m)]), b_ub=np.zeros(m), A_eq=np.hstack([P.T, np.zeros((33, m))]), b_eq=np.zeros(33), bounds=[(0, None)] * m + [(0, 1)] * m, method="highs") if m else None
        x = P[r.x[m:] > .5] if m else P
        k, x = len(x), x if len(x) else np.zeros((1, 33))
        print(nm, f"colour in {len(al)} roots", f"neutral fields that feel it {int((zero & brk & (Q.hand == 6)).sum())} ordinary, {int((zero & brk & (Q.hand == 0)).sum())} division, least {least}", f"{k} of {m} can be on with D = 0", f"colour force left {len(al[np.abs(al @ x.T).max(1) < 1e-6])} roots", f"our block {'+'.join(sorted(g[0] for g in algebra(block[np.abs(block @ x.T).max(1) < 1e-6])))}", sep=" | ", flush=True)


def onfile():
    """strings on file with one of their three-family places locked in SU(8)"""
    return [(k, n, len(z[4]) and "A7@2" in z[4]) for k in range(20) for n, z in enumerate(pickle.load(open(f"local/nolock/good{k}.pkl", "rb")))]


def file(first="0", step="1", seconds="100"):
    t0 = time.time()
    for q, (k, n, _lk) in enumerate(onfile()):
        if q % int(step) != int(first):
            continue
        if time.time() - t0 > float(seconds):
            print("CLOCK at", q)
            return
        try:
            s, p = string(f"{k}:{n}")
        except StopIteration:
            print(f"{k}:{n}", "no lock", flush=True)
            continue
        R = rows(s, p)
        pickle.dump((sorted(f"{a}@{w}" for a, _, w in s.G), R), open(f"local/safe/{k}_{n}.pkl", "wb"))
        w = {}
        for r in R:
            a = r[0].split("*")[0]
            a = "colour" if "colour" in a else a
            if a not in w or r[-1] < w[a][-1]:
                w[a] = r
        print(f"{k}:{n}", {a: (r[0], *r[4:]) for a, r in w.items()}, round(time.time() - t0), flush=True)


if __name__ == "__main__":
    {"fields": fields, "table": table, "file": file, "close": close, "chain": chain}[sys.argv[1]](*sys.argv[2:])
