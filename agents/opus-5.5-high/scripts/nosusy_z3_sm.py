# ruff: noqa: E501, E741
r"""Can scalar vevs take an SU(5) x hidden string of nosusy_z3_su5 to the Standard Model with exactly three families?  (task nosusy-z3)

SU(3) x SU(2) inside the SU(5) factor, Y = a T + X, T = diag(-1/3, -1/3, -1/3, 1/2, 1/2) on the 5, X in the Cartan algebra of everything else (hidden non-abelian groups included, E6 taken neutral).
SU(5) can only break through a massless scalar 10 with a neutral (1, 1) component (level 1: no adjoint), so with F the net fermion 10 and s the scalar 10 (same orientation):
    a = 1:     X(F) = 0,    net 5bar with X = 0,     net singlets 0,           X(s) = -1
    a = -1/5:  X(F) = 1/5,  net 5bar with X = -3/5,  net singlets 3 with X = 1,  X(s) = 1/5   (flipped)
All the other net weights must cancel in pairs.  Every condition is linear once the pairs are chosen; the search over pairs is complete (subspaces related by the hidden Weyl group merged by a signature).
Run: python FILE su5.json INDEX OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_z3_class import algebra
from nosusy_z3_model import Model
from nosusy_z3_su5 import chain
from scipy.optimize import linprog


def rref(m):
    """Reduced form of the rows (coefficients | value); None if there is no solution."""
    m, r = np.array(m, float), 0
    for j in range(m.shape[1] - 1):
        if r == len(m):
            break
        i = r + int(np.abs(m[r:, j]).argmax())
        if abs(m[i, j]) < 1e-6:
            continue
        m[[r, i]] = m[[i, r]]
        m[r] /= m[r, j]
        k = np.arange(len(m)) != r
        m[k] -= np.outer(m[k, j], m[r])
        r += 1
    if len(m) > r and np.abs(m[r:, -1]).max() > 1e-5:
        return None
    return m[:r]


def reduce(state, row):
    """Row modulo the state."""
    row = np.array(row, float)
    for x in state:
        j = int(np.flatnonzero(np.abs(x[:-1]) > 1e-6)[0])
        row = row - row[j] * x
    return row


def add(state, row):
    row = reduce(state, row)
    if np.abs(row[:-1]).max() < 1e-6:
        return state if abs(row[-1]) < 1e-5 else None
    return rref(np.vstack([state, row]))


def netweights(p, s, H):
    """{'10', '5b', '1'}: {hidden weight: net number}."""
    lab = [tuple(x) for x in np.round(p @ s.T).astype(int)]
    kind = {(0, 1, 0, 0): ("10", 1), (0, 0, 1, 0): ("10", -1), (0, 0, 0, 1): ("5b", 1), (1, 0, 0, 0): ("5b", -1), (0, 0, 0, 0): ("1", 1)}
    n = {k: {} for k in ("10", "5b", "1")}
    rnd = np.random.default_rng(4).normal(size=(H.shape[1], 3))
    for a, c in zip(lab, p @ H, strict=True):
        if a in kind:
            k, sg = kind[a]
            for v, w in ([(c, 1), (-c, -1)] if k == "1" else [(sg * c, sg)]):
                h = tuple(np.round(v @ rnd, 3) + 0.)
                n[k].setdefault(h, [v, 0])[1] += w
    return {k: [(v, c) for v, c in d.values() if c] for k, d in n.items()}


def mark(st, groups):
    """Signature of an affine subspace up to the hidden Weyl group: for each list of weights, the sorted (value at the point nearest to 0, length of the free part)."""
    n = st.shape[1] - 1
    if len(st):
        q = np.linalg.pinv(st[:, :-1])
        x0, P = q @ st[:, -1], np.eye(n) - q @ st[:, :-1]
    else:
        x0, P = np.zeros(n), np.eye(n)
    out = [len(st), round(float(x0 @ x0), 3)]
    for g in groups:
        if len(g):
            v = np.round(np.c_[g @ x0, ((g @ P)**2).sum(1)], 3) + 0.
            out.append(v[np.lexsort(v.T)].tobytes())
    return tuple(out)


def pairings(state, plus, minus, target, W):
    """All states, up to the hidden Weyl group, where `minus` cancels against `plus` except one element of plus, which takes the value target."""
    states = {0: (state, tuple(range(len(plus))))}
    plus = np.array(plus)
    for c, m in enumerate(minus):
        new = {}
        for st, free in states.values():
            for i in free:
                x = add(st, np.r_[plus[i] - m, 0.])
                if x is not None:
                    f = tuple(j for j in free if j != i)
                    new.setdefault(mark(x, (plus[list(f)], np.array(minus[c + 1:]), W)), (x, f))
        states = new
        print("   pairs", c + 1, "subspaces", len(states), flush=True)
    out = {}
    for st, free in states.values():
        st = add(st, np.r_[plus[free[0]], target])
        if st is not None:
            out[mark(st, (W,))] = st
    return list(out.values())


def singles(state, W, C, value):
    """X in the affine space `state` with the net charges of the singlets equal to {value: 1} (value None: nothing left).  W weights, C net numbers per copy."""
    q = np.linalg.pinv(state[:, :-1])
    k0, co = W @ (q @ state[:, -1]), W - W @ q @ state[:, :-1]          # w.X = k0 + co.(free part)
    move = np.abs(co).max(1) > 1e-6

    def total(v):
        c = Counter()
        for x, m in zip(np.round(v, 3) + 0., C, strict=True):
            c[x] += m
        return {a: b for a, b in c.items() if b and a > 0}
    want = {} if value is None else {value: 1}
    # the part that does not move has to be right up to what moves
    if not move.any():
        if total(k0) == want:
            return [q @ state[:, -1]]
        return []
    pos = [i for i in np.flatnonzero(move)]
    i = pos[0]
    out, seen = [], set()
    rows = [np.r_[W[i], 0.]] + [np.r_[W[i] - W[j], 0.] for j in pos if C[i] * C[j] < 0 and np.abs(co[i] - co[j]).max() > 1e-6]
    rows += [np.r_[W[i] - W[j], 0.] for j in np.flatnonzero(~move) if C[i] * C[j] < 0]
    if value is not None:
        rows += [np.r_[W[i], value], np.r_[W[i], -value]]
    for r in rows:
        x = add(state, r)
        if x is None or (g := mark(x, (W,))) in seen:
            continue
        seen.add(g)
        out += singles(x, W, C, value)
        if len(out) > 200:
            break
    return out


def search(p, sc, al, f, verbose=True):
    s = chain(al[f][1])
    J = np.zeros((3, 25))
    for k in range(3):
        J[k, 16 + 3 * k:19 + 3 * k] = 1
    e6 = [t for n, t in al if n in ("E6", "E7", "E8")]
    _, d, vt = np.linalg.svd(np.vstack([s, J, *e6]))
    H = vt[(np.abs(d) > 1e-8).sum():].T
    n = netweights(p, s, H)
    if sum(c for _, c in n["10"]) < 0:
        s = s[::-1]
        n = netweights(p, s, H)
    lab = np.round(sc @ s.T).astype(int)
    tens = [x @ H for x, l in zip(sc, lab, strict=True) if tuple(l) == (0, 1, 0, 0)] + [-x @ H for x, l in zip(sc, lab, strict=True) if tuple(l) == (0, 0, 1, 0)]
    _, i = np.unique(np.round(np.array(tens).reshape(-1, H.shape[1]) @ np.random.default_rng(4).normal(size=H.shape[1]), 3), return_index=True)
    tens = [tens[j] for j in i]
    if verbose:
        print("hidden rank", H.shape[1], "net weights", {k: len(v) for k, v in n.items()}, "scalar tens", len(tens), flush=True)
    plus = [v for v, c in n["5b"] for _ in range(abs(c) // 3) if c > 0]
    minus = [v for v, c in n["5b"] for _ in range(abs(c) // 3) if c < 0]
    W, C = np.array([v for v, c in n["1"]]), np.array([c // 3 for v, c in n["1"]])
    out = []
    if len(n["10"]) != 1:
        return n, s, H, None
    for a, xf, x5, x1, xs in ((1., 0., 0., None, -1.), (-.2, .2, -.6, 1., .2)):
        for t in tens:
            st = add(np.zeros((0, H.shape[1] + 1)), np.r_[n["10"][0][0], xf])
            st = add(st, np.r_[t, xs]) if st is not None else None
            if st is None:
                continue
            ss = pairings(st, plus, minus, x5, W)
            sol = {}
            for x in ss:
                for X in singles(x, W, C, x1):
                    sol[tuple(np.round(X, 4))] = X
            if verbose:
                print("a", a, "subspaces after the 5bar", len(ss), "dimensions left", Counter(H.shape[1] - len(x) for x in ss), "solutions", len(sol), flush=True)
            out += [(a, X) for X in sol.values()]
    return n, s, H, out


def fund(s):
    """Fundamental weights of the chain; the 5 has highest weight w1 with s = chain (5bar highest = e4)."""
    return np.linalg.inv(s @ s.T) @ s


def hyper(s):
    """T with value -1/3 on the triplet and 1/2 on the doublet of the 5 (weights w1, w1 - s1, ...)."""
    return -fund(s)[2] * 5 / 6


def colour(s):
    """Vector c with c.p = -triality / 3 modulo 1 for the SU(3) of the chain."""
    return (s[0] * 2 + s[1]) / 3


def weak(s):
    return s[3]


if __name__ == "__main__":
    m = next(x for x in json.loads(open(sys.argv[1]).read()) if x["i"] == int(sys.argv[2]))
    st = Model("E", m["v"], m["delta"]).massless()
    al = algebra(st["roots"])
    p = st["fe"][1][st["fe"][2][:, 0] > 0]
    sc = st["sc"][1]                                                   # both orientations
    n, s, H, sol = search(p, sc, al, m["factor"])
    out = []
    q, R = st["sc"][1], st["sc"][2]
    q = q[R[:, 1:4].sum(1) > 0]                                        # the holomorphic fields: D-terms sum q |phi|^2
    for a, X in sol or []:
        T = a * hyper(s)
        Y = H @ X + T
        z = q[np.abs(q @ Y) < 1e-4]
        u = np.unique(np.round(z, 4), axis=0)
        ten = np.abs(u @ s.T).max(1) > .5                              # breaks SU(5)
        r = linprog(-ten.astype(float), A_eq=np.vstack([u.T, np.ones(len(u))]), b_eq=np.r_[np.zeros(25), 1.], method="highs") if ten.any() else None
        flat = bool(r is not None and r.status == 0 and -r.fun > 1e-6)
        rank = 0
        if flat:                                                       # largest support of a D-flat direction
            sup = np.array([linprog(-np.eye(len(u))[i], A_eq=np.vstack([u.T, np.ones(len(u))]), b_eq=np.r_[np.zeros(25), 1.], method="highs").fun < -1e-7 for i in range(len(u))])
            rank = int(np.linalg.matrix_rank(u[sup], tol=1e-4))
        # electric charges of colour singlets (fermions and scalars): every state, colour triality included
        both = np.vstack([p, sc])
        tri = np.round(3 * (both @ colour(s))) % 3
        wk = np.round(both @ weak(s)).astype(int)
        Q = both @ Y + wk / 2
        fr = np.abs((Q - tri / 3) % 1 * 1.)
        fr = int((np.minimum(fr, 1 - fr) > 1e-3).sum())
        out.append({"a": a, "X": X.round(6).tolist(), "Y": Y.round(6).tolist(), "kY": round(float(2 * Y @ Y), 4), "singlets": len(u), "flat with a 10": flat, "rank broken": rank, "states with a fractional charge": fr})
    c = Counter((o["a"], o["kY"], o["flat with a 10"], o["rank broken"], o["states with a fractional charge"] > 0) for o in out)
    for k, v in sorted(c.items(), key=lambda t: (not t[0][2], t[0][1])):
        print("a, k_Y, D-flat direction with a 10, rank of its charges, fractional charges:", k, ":", v)
    with open(sys.argv[3], "w") as f:
        json.dump({"i": m["i"], "v": m["v"], "delta": m["delta"], "factor": m["factor"], "simple": s.tolist(), "sol": out}, f)
