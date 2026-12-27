# ruff: noqa: E501
"""Random attack on the lemma and theorem of local-adjoint-theorem.md (task skeptic-2). Own code.

A simply laced algebra is built from its roots with an explicit cocycle eps(a, b). Two random isometries W1, W2 (Weyl
elements, diagram automorphisms, swaps of equal blocks; they need not commute) are lifted to automorphisms
E_r -> u(r) E_(W r), u solved from u(a+b) eps(a, b) = u(a) u(b) eps(W a, W b), with random phases of order 1, 2, 3, 6 on
the simple roots. P = <g1, g2>. For every charge alpha = projection of a root on the space fixed by W1, W2 with
alpha^2 = 1 and an invariant state (a gauge boson of level 2): the number of roots, the action of P on them, and the
sign character eps. Then for each simple factor: eps is the same on all its roots, and the states with character eps
that are neutral under the rest contain its adjoint, zero weights included.
With hypothesis 3 (no root orthogonal to the fixed space) any other answer is a counterexample. Cases without it
are kept apart. Run: python FILE [TRIALS] [SEED]
"""

import sys
from collections import Counter

import numpy as np

EDGES = {"A": lambda n: [(i, i + 1) for i in range(n - 1)],
         "D": lambda n: [(i, i + 1) for i in range(n - 2)] + [(n - 3, n - 1)],
         "E": lambda n: [(0, 2), (2, 3), (1, 3)] + [(i, i + 1) for i in range(3, n - 1)]}  # fmt: skip
SETS = ["A1 A1", "A2 A2", "A3", "A4", "A5", "A6", "A7", "D4", "D5", "D6", "E6", "A3 A3", "A2 A2 A2",
        "A1 A1 A1 A1", "A2 A2 A2 A2", "D4 D4", "A4 A4", "A5 A5", "E6 E6", "D5 D5", "E7", "E8", "A2 A2 A3"]  # fmt: skip


class Algebra:
    def __init__(self, name):
        self.blocks = name.split()
        n = [int(b[1:]) for b in self.blocks]
        self.off = np.cumsum([0, *n])
        c = 2 * np.eye(self.off[-1], dtype=int)
        for b, o in zip(self.blocks, self.off, strict=False):
            for i, j in EDGES[b[0]](int(b[1:])):
                c[o + i, o + j] = c[o + j, o + i] = -1
        self.c, self.n = c, len(c)
        self.b = np.triu(c, 1) + np.eye(self.n, dtype=int)  # eps(a, b) = (-1)^(a B b)
        seen = {tuple(x) for x in np.eye(self.n, dtype=int).tolist()}
        todo = list(seen)
        while todo:
            x = np.array(todo.pop())
            p = c @ x
            for i in range(self.n):
                y = x.copy()
                y[i] -= p[i]
                if tuple(y) not in seen:
                    seen.add(tuple(y.tolist()))
                    todo.append(tuple(y.tolist()))
        self.roots = np.array(sorted(seen))
        self.idx = {tuple(r): i for i, r in enumerate(self.roots.tolist())}
        self.autos = self.diagram()

    def diagram(self):
        """Automorphisms of the Dynkin diagram as matrices on row vectors."""
        out, n = [], self.n

        def go(p):
            if len(p) == n:
                out.append(np.eye(n, dtype=int)[p])
                return
            i = len(p)
            for j in range(n):
                if j not in p and all(self.c[j, p[k]] == self.c[i, k] for k in range(i)):
                    if len(out) < 60:
                        go([*p, j])

        go([])
        return out

    def eps(self, a, b):
        return (-1) ** int(a @ self.b @ b % 2)

    def isometry(self, rng):
        w = np.eye(self.n, dtype=int)
        for _ in range(max(0, rng.integers(-4, 4))):  # none in five cases of eight
            r = self.roots[rng.integers(len(self.roots))]
            w = w @ (np.eye(self.n, dtype=int) - np.outer(self.c @ r, r))
        if rng.random() < 0.7:
            w = w @ self.autos[rng.integers(len(self.autos))]
        return w

    def lift(self, w, rng):
        """(perm, u): E_r -> u(r) E_(r w). u by height induction from simple roots."""
        perm = np.array([self.idx[tuple(x)] for x in (self.roots @ w).tolist()])
        order = [1, 1, 2, 3, 6][rng.integers(5)]
        sim = np.eye(self.n, dtype=int)
        u = {tuple(s): np.exp(2j * np.pi * rng.integers(order) / order) for s in sim.tolist()}
        pos = sorted((r for r in self.roots.tolist() if min(r) >= 0), key=sum)
        for r in pos:
            if tuple(r) in u:
                continue
            for s in sim:
                q = np.array(r) - s
                if tuple(q.tolist()) in u:
                    u[tuple(r)] = (
                        u[tuple(q.tolist())]
                        * u[tuple(s.tolist())]
                        * self.eps(q @ w, s @ w)
                        * self.eps(q, s)
                    )
                    break
        for r in pos:  # [E_r, E_-r] = eps(r, -r) r.H is kept: u(r) u(-r) = 1 times signs
            a = np.array(r)
            u[tuple((-a).tolist())] = self.eps(a, a) * self.eps(a @ w, a @ w) / u[tuple(r)]
        return perm, np.array([u[tuple(r)] for r in self.roots.tolist()])

    def check(self, w, lift, rng):
        perm, u = lift
        for _ in range(60):
            i, j = rng.integers(len(self.roots), size=2)
            s = tuple((self.roots[i] + self.roots[j]).tolist())
            if s in self.idx:
                a, b = self.roots[i], self.roots[j]
                assert (
                    abs(u[self.idx[s]] * self.eps(a, b) - u[i] * u[j] * self.eps(a @ w, b @ w))
                    < 1e-9
                )


def trial(al, rng, gens=2):
    ws = [al.isometry(rng) for _ in range(gens)]
    size = []
    x = np.eye(al.n, dtype=int)
    for w in (*ws, ws[0] @ ws[-1]):
        y, k = w, 1
        while (y != x).any():
            y, k = y @ w, k + 1
        size.append(k)
    ls = [al.lift(w, rng) for w in ws]
    for w, li in zip(ws, ls, strict=True):
        al.check(w, li, rng)
    # projection on the fixed space, orthogonal for the Cartan form
    m = np.hstack([w - np.eye(al.n) for w in ws])  # row vectors x with x m = 0
    _, s, v = np.linalg.svd(m.T)
    fx = v[(s > 1e-9).sum() :]
    if not len(fx):
        return None
    pr = al.c @ fx.T @ np.linalg.inv(fx @ al.c @ fx.T) @ fx
    al_ = np.round(al.roots @ pr, 6) + 0.0
    nrm = np.einsum("ni,ij,nj->n", al_, al.c, al_)
    hyp3 = bool((nrm > 1e-6).all())
    groups = {}
    for i, a in enumerate(map(tuple, al_.tolist())):
        if abs(nrm[i] - 1) < 1e-5:
            groups.setdefault(a, []).append(i)
    eps, issues = {}, []
    for a, ids in groups.items():
        k = len(ids)
        mats = []
        for perm, u in ls:
            t = np.zeros((k, k), complex)
            for x, i in enumerate(ids):
                t[ids.index(perm[i]), x] = u[i]
            mats.append(t)
        inv = k - np.linalg.matrix_rank(np.vstack([t - np.eye(k) for t in mats]), 1e-7)
        if not inv:
            if hyp3 and k != 2:
                issues.append(("number of roots", k))
            continue
        tr = [np.trace(t) for t in mats]
        if hyp3:
            if k != 2 or inv != 1:
                issues.append(("roots, invariants", k, int(inv)))
                continue
            ch = tuple(complex(np.round(t - 1, 6)) for t in tr)
            if any(abs(c - 1) > 1e-5 and abs(c + 1) > 1e-5 for c in ch) or all(
                abs(c - 1) < 1e-5 for c in ch
            ):
                issues.append(("character", ch))
                continue
            # the sign must be the exchange of the two roots
            if any(
                (perm[ids[0]] != ids[0]) != (c.real < 0)
                for (perm, _), c in zip(ls, ch, strict=True)
            ):
                issues.append(("sign is not the exchange", ch))
            eps[a] = tuple(round(c.real) for c in ch)
        else:
            eps[a] = (k, int(inv))
    kinds = Counter()
    if hyp3 and eps:
        kinds = factors(al, eps, ls, ws, issues)
    return hyp3, len(eps), issues, tuple(sorted(size[:2])), kinds, eps


def factors(al, eps, ls, ws, issues):
    """Connected level-2 factors whose roots all have norm 1; eps constant; zero weights of character eps."""
    a = np.array(list(eps))
    g = np.round(a @ al.c @ a.T, 5)
    left, out = set(range(len(a))), Counter()
    keys = list(eps)
    while left:
        grp = [left.pop()]
        for i in grp:
            new = {j for j in left if abs(g[i, j]) > 1e-6}
            left -= new
            grp += new
        ch = {eps[keys[i]] for i in grp}
        if len(ch) > 1:
            issues.append(("eps not constant on a component", ch))
            continue
        ch = ch.pop()
        rk = np.linalg.matrix_rank(a[grp], 1e-4)
        # zero weights with character eps: Cartan vectors x with x W_i = eps_i x
        m = np.hstack([w - c * np.eye(al.n) for w, c in zip(ws, ch, strict=True)])
        zero = al.n - np.linalg.matrix_rank(m, 1e-7)
        name = {(2, 1): "SU(2)", (6, 2): "SU(3)", (12, 3): "SU(4)"}.get(
            (len(grp), int(rk)), "other"
        )
        out[name] += 1
        # triplet or octet: the weights alpha with character eps are there; the adjoint needs rk zero weights
        if name in ("SU(2)", "SU(3)") and zero < rk:
            issues.append(("no room for the zero weights", name, int(zero)))
    return out


def heisenberg():
    """Hypothesis 3 broken: SU(4) on (2 x 2), g1 = exchange of the second index, g2 = its sign."""
    al = Algebra("A3")
    e = np.eye(4, dtype=int)  # e_i, i = (a, s) = 0:(0,0) 1:(0,1) 2:(1,0) 3:(1,1)
    sim = e[:3] - e[1:]
    p = e[[1, 0, 3, 2]]
    vecs = al.roots @ sim
    back = {tuple(v): i for i, v in enumerate(vecs.tolist())}
    # matrix units: E_ij -> E_p(i)p(j); sign (-1)^(s_i + s_j)
    alpha = [
        i for i, v in enumerate(vecs) if tuple(v[:2] + 0) and v[0] + v[1] == 1 and v[2] + v[3] == -1
    ]
    ch = Counter()
    m1 = np.zeros((4, 4))
    for x, i in enumerate(alpha):
        m1[alpha.index(back[tuple((vecs[i] @ p).tolist())]), x] = 1
    m2 = np.diag([(-1.0) ** (abs(vecs[i][1]) + abs(vecs[i][3])) for i in alpha])
    assert np.abs(m1 @ m2 - m2 @ m1).max() < 1e-12
    for s1 in (1, -1):
        for s2 in (1, -1):
            pr = (np.eye(4) + s1 * m1) @ (np.eye(4) + s2 * m2) / 4
            ch[s1, s2] = round(np.trace(pr))
    print(
        "SU(4) -> SU(2) level 2 by a clock and shift pair: states of charge alpha by character",
        dict(ch),
    )


def main(trials="20000", seed="7"):
    heisenberg()
    rng = np.random.default_rng(int(seed))
    algs = {s: Algebra(s) for s in SETS}
    n, fac, orders, bad, no3 = Counter(), Counter(), Counter(), [], Counter()
    for _ in range(int(trials)):
        name = SETS[rng.integers(len(SETS))]
        r = trial(algs[name], rng)
        if r is None:
            n["no fixed space"] += 1
            continue
        hyp3, k, issues, od, kinds, eps = r
        n["hypothesis 3" if hyp3 else "without it", "with level-2 roots" if k else "none"] += 1
        fac += kinds
        if hyp3 and k:
            orders[od] += 1
            n["nontrivial shape: eps on both generators seen"] += any(
                x == (-1, -1) for x in eps.values()
            )
        if not hyp3:
            no3 += Counter(eps.values())
        bad += [(name, od, x) for x in issues]
    print("trials", trials, {str(k): v for k, v in n.items()})
    print(
        "level-2 components", dict(fac), "| orders of W1, W2 with most cases", orders.most_common(8)
    )
    print("counterexamples with hypothesis 3:", len(bad), bad[:5])
    print("without it, (roots on a level-2 charge, invariant states):", dict(no3))


if __name__ == "__main__":
    main(*sys.argv[1:])
