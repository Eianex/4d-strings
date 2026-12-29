# ruff: noqa: E501, E741
r"""Discrete remnants of gauged baryon and lepton number that forbid udd, QQQL and uude to all orders and let every whole-charged extra pair weigh, with D = 0  (task relations-17)

A gauge element chi acts on the charge lattice.  Kinds come in three equal copies.  With hypercharge used to put Q at 0:  u h, d -h, H_d h, H_u -h, L l, e -l-h.
Forbidden when non-zero: udd h; QQQL and uude l; QLd, LLe l - h.  Patterns of order 3: "triality" (h, l) = (1, 1), "all five" (1, 2); "hexality" = (0, 1) of order 3 times matter parity (1, 0) of order 2.
COMPLETE: all homomorphisms of the lattice to Z3 (3^18 or so) are listed in blocks; kept when for u, d, e and doublets #(kind in class c) - #(mirror in class -c) is one in the wanted class and zero elsewhere,
that is, when no whole-charged pair is left without partner.  Then D = 0 for each different set of invariant neutral fields; one infeasible programme gives a charge y that rules out many sets at once.
Then, for every set with D = 0 (cone of the fields that can really be on, so a "no" holds to all orders): masses of the pairs, Yukawas.
Neutral fields: only singlets of the factors that confine the half charges.
Run: python relations17_remnant.py SCAN2.json FORCES.json OUT.json [JOIN.json]
"""
import json
import sys
import time

import numpy as np
from asym_planes_all import second
from asym_planes_classes import Affine
from asym_planes_lattice import states
from asym_planes_scan import basis, colour
from relations15_forced import mates
from relations16_forced import Case, Torus, solve
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

PATTERNS = {"triality": ((3, 1, 1),), "all five": ((3, 1, 2),), "hexality": ((3, 0, 1), (2, 1, 0))}
KINDS = (("u", "~u"), ("d", "~d"), ("L or H_d", "H_u"), ("e", "~e"))
WANT = {"u": lambda h, l: h, "d": lambda h, l: -h, "e": lambda h, l: -l - h, "L or H_d": lambda h, l: l}


def case(name, x, w, all_on=False):
    c = Case(name, x, w, all_on)
    co, w2 = colour(name.split()[0])
    r, k, T = states(name.split()[0], second(name), [np.array(v) for v in x])
    B = basis(np.vstack([r[k == 1], T, co, w2[None]]))
    c.s.roots = np.round(np.vstack([co, w2]) @ np.linalg.pinv(B)).astype(int)   # rows of the roots of colour and weak
    return c


def table(G, N):
    """All combinations of the rows of G modulo N."""
    T = np.zeros((1, G.shape[1]), np.uint8)
    for g in G:
        T = np.concatenate([(T + k * g.astype(np.uint8)) % N for k in range(N)])
    return T


def elements(c, N, h, l):
    """{(bit mask of invariant neutral fields, classes of the flavoured kinds): chi} for all elements of order N with the wanted classes."""
    st = c.s.st
    z = Affine(N, len(c.s.st["Q"][0][0]))
    for n in [*c.s.roots, st["Q"][0][0]]:
        z = z.impose(n, 0)
    G, p, f = z.G % N, z.p % N, len(z.G)
    assert all(np.gcd(v[v > 0].min(initial=N), N) == 1 or not v.any() for v in G)
    blocks = [(a, [v[0] for v in st.get(a, [])], [v[0] for v in st.get(b, [])]) for a, b in KINDS]
    F = np.array([n for _, X, Y in blocks for n in X + Y])
    M = np.array([v[0] for v in c.S])
    k = f // 2
    A, B = table(G[:k], N), table(G[k:], N)
    FA, FB = (A.astype(int) @ F.T % N).astype(np.uint8), ((B.astype(int) + p) @ F.T % N).astype(np.uint8)
    NA, NB = (A.astype(int) @ M.T % N).astype(np.uint8), ((B.astype(int) + p) @ M.T % N).astype(np.uint8)
    bit = 1 << np.arange(len(M), dtype=np.uint64)
    out, total = {}, 0
    for i in range(len(A)):
        rows, at = np.arange(len(B)), 0
        for a, X, Y in blocks:
            want, n = WANT[a](h, l) % N, len(X)
            V = (FB[rows][:, at:at + n + len(Y)] + FA[i, at:at + n + len(Y)]) % N
            ok = np.ones(len(rows), bool)
            for cl in range(N - 1):                                     # the last class follows from the total
                ok &= (V[:, :n] == cl).sum(1) - (V[:, n:] == -cl % N).sum(1) == (cl == want)
            rows, at = rows[ok], at + n + len(Y)
            if not len(rows):
                break
        if not len(rows):
            continue
        total += len(rows)
        mask = ((NB[rows] + NA[i]) % N == 0) @ bit
        cls = (FB[rows] + FA[i]) % N
        for m, v, j in zip(mask.tolist(), map(bytes, cls), rows, strict=True):
            if (m, v) not in out:
                out[m, v] = (A[i], B[j])
    return {k: ((a.astype(int) + b + p) % N) for k, (a, b) in out.items()}, total, f


def members(m):
    return [i for i in range(64) if m >> i & 1]


class Flat:
    """D = 0 for sets of neutral fields given as bit masks, with a store of cuts: a set needs at least one field of every cut."""

    def __init__(self, c):
        self.c, self.cuts, self.memo, self.none = c, [], {}, np.abs(c.A).max() < 1e-6

    def __call__(self, m):
        if self.none:
            return True
        if any(not m & k for k in self.cuts):
            return False
        if m not in self.memo:
            i = members(m)
            self.memo[m] = bool(i) and Torus(self.c.p[i], self.c.A).least(np.zeros(len(i)), self.c.b) is not None
            if not self.memo[m]:
                self.cut(i)
        return self.memo[m]

    def cut(self, i):
        """y with y.p >= 0 on the set and y.b = -1; the fields with y.p < 0 are a cut (as few as the programme gives)."""
        t = self.c.t
        q, b, n = t.q, t.side(self.c.b), len(t.q)
        o = [j for j in range(n) if j not in set(i)]
        k = q.shape[1]
        r = solve(np.r_[np.zeros(2 * k), np.ones(len(o))], A_ub=np.vstack([np.c_[-q[i], q[i], np.zeros((len(i), len(o)))], np.c_[-q[o], q[o], -np.eye(len(o))]]), b_ub=np.zeros(n), A_eq=np.r_[b, -b, np.zeros(len(o))][None], b_eq=[-1], bounds=(0, None))
        if r.status == 0:
            y = r.x[:k] - r.x[k:2 * k]
            self.cuts.append(sum(1 << j for j in range(n) if q[j] @ y < -1e-7))


    def sift(self, masks):
        """The maximal masks with D = 0 (no other one contains them), largest first; every new cut is applied to all at once.
        Enough for a "no": a smaller set has a smaller cone, and once all mirrors have a partner the classes of what is left follow from the count."""
        m = np.unique(np.asarray(masks, np.uint64))
        m = m[np.argsort(-np.bitwise_count(m).astype(int), kind="stable")]
        for k in self.cuts:
            m = m[m & np.uint64(k) != 0]
        good = []
        while len(m):
            n = len(self.cuts)
            if self(int(m[0])):
                good.append(int(m[0]))
                m = m[m & ~m[0] != 0]
            else:
                m = m[1:]
            for k in self.cuts[n:]:
                m = m[m & np.uint64(k) != 0]
        return good


def match(M):
    return int((maximum_bipartite_matching(csr_matrix(np.array(M, int))) >= 0).sum())


def judge(c, m, chis):
    """Masses and Yukawas with the invariant fields of the mask m.  chis = [(N, h, l, chi)]."""
    full = c.p, c.t
    i = np.array(members(m))
    c.p, c.t = c.p[i], Torus(c.p[i], c.A)
    try:
        i = i[c.on()]
    finally:
        c.p, c.t = full
    T, memo = Torus(c.p[i], c.A), {}

    def cone(q):
        k = tuple(np.round(q, 4) + 0.)
        if k not in memo:
            memo[k] = T.least(np.zeros(len(i)), -q) is not None
        return memo[k]
    st = c.s.st
    is_ = lambda v, f: all(int(v[0] @ chi) % N == f(h, l) % N for N, h, l, chi in chis)   # noqa: E731
    left = {}
    for a, b in KINDS:
        X, Y = st[a], st.get(b, [])
        left[a] = len(X) - match([[cone(x[1] + y[1]) for y in Y] + [is_(x, WANT[a])] for x in X])
    Q = st["Q"][0][1]
    up = any(is_(u, WANT["u"]) and is_(g, lambda h, l: -h) and cone(Q + u[1] + g[1]) for u in st["u"] for g in st["H_u"])
    down = any(is_(d, WANT["d"]) and is_(g, lambda h, l: h) and cone(Q + d[1] + g[1]) for d in st["d"] for g in st["L or H_d"])
    lep = any(is_(e, WANT["e"]) and is_(x, WANT["L or H_d"]) and is_(g, lambda h, l: h) and cone(e[1] + x[1] + g[1]) for e in st["e"] for x in st["L or H_d"] for g in st["L or H_d"])
    odd = {}
    for a, b in mates(st):
        if a in ("u", "d", "e", "L or H_d", "~u", "~d", "~e", "H_u"):
            continue
        X, Y = st[a], st[b]
        odd[f"{a} | {b}"] = [len(X), len(Y), match([[cone(x[1] + y[1]) for y in Y] for x in X])]
    return {"on": i.tolist(), "rank": int(np.linalg.matrix_rank(c.p[i], tol=1e-6)), "massless kinds": left, "Yukawas u, d, e": [up, down, lep], "odd kinds, mirrors, massive": odd}


def study(c):
    flat, out = Flat(c), {}
    for name, pat in PATTERNS.items():
        t0 = time.time()
        E = [elements(c, *p) for p in pat]
        r = {"elements": [e[1] for e in E], "dimension": E[0][2]}
        lists = []
        for (el, _, _), p in zip(E, pat, strict=True):
            sets = {}
            for m, v in el:
                sets.setdefault(m, []).append(v)
            good = {}
            for m in flat.sift(list(sets)):
                good[m] = [(p, el[m, v]) for v in sets[m]]
            lists.append(good)
        r["sets, maximal ones with D = 0"] = [[len({m for m, _ in e[0]}) for e in E], [len(g) for g in lists]]
        if len(pat) == 1:
            todo = [(m, [[(*p, chi)] for p, chi in v]) for m, v in lists[0].items()]
        else:
            one, two = (np.array(list(z), np.uint64) for z in lists)
            u = np.unique(np.concatenate([np.unique(one & k) for k in two])) if len(one) and len(two) else []
            todo = []
            for m in flat.sift(u):                                     # one or more ways to write the set as a product
                w = [(a, b) for b in lists[1] if m & b == m for a in lists[0] if a & b == m][:6]
                todo.append((m, [[(*p, x), (*q, y)] for a, b in w for p, x in lists[0][a][:2] for q, y in lists[1][b][:2]]))
            r["maximal products with D = 0"] = len(todo)
        todo.sort(key=lambda t: -t[0].bit_count())
        res, start = [], time.time()
        for n, (m, V) in enumerate(todo):
            if time.time() - start > 600 or sum(not any(j["massless kinds"].values()) and all(j["Yukawas u, d, e"]) for j in res) >= 40:
                r["judged only"] = [n, len(todo)]
                break
            for v in V[:6]:
                j = judge(c, m, v)
                j["chi"] = [[N, h, l, chi.tolist()] for N, h, l, chi in v]
                res.append(j)
        ok = [j for j in res if not any(j["massless kinds"].values())]
        yes = [j for j in ok if all(j["Yukawas u, d, e"])]
        r["all whole-charged pairs massive"], r["and Yukawas"] = len(ok), len(yes)
        loss = lambda j: (sum(j["massless kinds"].values()), 3 - sum(j["Yukawas u, d, e"]), sum(max(a, b) - k for a, b, k in j["odd kinds, mirrors, massive"].values()), -len(j["on"]))   # noqa: E731
        r["best"] = sorted(res, key=loss)[:5]
        r["seconds"] = round(time.time() - t0, 1)
        out[name] = r
    return out


if __name__ == "__main__":
    scan, F, out = json.loads(open(sys.argv[1]).read()), json.loads(open(sys.argv[2]).read())["strings"], []
    join = {z[0] for z in json.loads(open(sys.argv[4]).read())} if len(sys.argv) > 4 else None
    for i, r in enumerate(F):
        if r["confining"] == "none" or join is not None and i not in join:
            continue
        c = case(r["case"], scan[r["case"]][r["kind"]]["x"], r["w"])
        line = {"index": i, **{k: r[k] for k in ("case", "kind", "kY", "confining")}, "neutral": len(c.p), "D = 0": c.solvable(), "patterns": {}}
        if line["D = 0"] and "H_u" in c.s.st:
            line["patterns"] = study(c)
        out.append(line)
        print(i, r["case"], r["kind"], r["kY"], r["confining"], line["D = 0"], {p: {k: v for k, v in g.items() if k != "best"} | {"best": g["best"] and [g["best"][0][k] for k in ("rank", "massless kinds", "Yukawas u, d, e", "odd kinds, mirrors, massive")]} for p, g in line["patterns"].items()}, flush=True)
        json.dump(out, open(sys.argv[3], "w"))
