"""D-flat directions of A6 and B10 that carry the vevs of the mass terms (task z3xz6-check, part 2).

D = 0 of the whole group with the Fayet-Iliopoulos term: sum_i |v_i|^2 q_i = - c Tr q, c > 0 (the
sign of m^2 = + g^2 M_s^2 / (48 pi^2) q Tr q), on the 14 charges. Off-diagonal D-terms vanish
because no two components with a vev in the same multiplet differ by a root. Mixed-integer program
(scipy HiGHS), then an exact rational solution of the final set.
`largest NAME`   the D-flat set with most fields, and the ranks of all mass matrices with it only.
`small NAME`     fields removed one by one while D = 0 is solvable, every fractional pair keeps
                 an allowed mass matrix of full rank (k <= 4), and the group breaks to the SM.
`descend NAME`   independent of the program: least |D|^2 over complex vevs of all the singlets, with
                 every generator of the group, for both signs of the Fayet-Iliopoulos term.
`certificate B10`   exact rational Farkas vector on the invariants of the hidden SU(4) x SU(2).
`cubic NAME`     least k of the up Yukawa and of the dimension-4 operators u d d, Q L d, L L e, with
                 all singlets and, for A6, with the D-flat sets.
`triplet`        order of the weak-triplet mass of A6 with the largest D-flat set.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE MODE NAME [KMAX]
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import sympy as sp
import z3xz6_check_content as ct
import z3xz6_check_fields as zf
import z3xz6_check_orders as zo
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

FRACTIONAL = {
    "A6": ["(1, 0, 0, -1)", "(0, 0, 1, 0)", "(0, 0, 0, 3)"],
    "B10": ["(1, 0, 1, 2)", "(1, 0, 0, -1)", "(0, 0, 1, 0)", "(0, 0, 0, 3)"],
}


class Flat:
    def __init__(self, name):
        self.name, self.f = name, zf.Fields(name)
        self.s = zo.true_singlets(self.f)
        self.q = np.array([x.charge for x in self.f.f], dtype=np.int64)
        self.t = self.q.sum(0)
        v = np.array([c for n in self.f.ch for (c, r) in self.f.ch[n] if r[0] == 1])
        self.v = v
        roots = {tuple(x) for x in v}
        up = zo.lowering(self.f)
        # connected components under the simple roots = multiplets
        comp = {i: i for i in range(len(self.q))}

        def find(i):
            while comp[i] != i:
                i = comp[i]
            return i

        for t in up:
            for i, j in t.items():
                comp[find(i)] = find(j)
        self.clash = [
            (i, j)
            for i, j in itertools.combinations(self.s, 2)
            if find(i) == find(j) and tuple(self.q[i] - self.q[j]) in roots
        ]
        self.multiplet = {i: find(i) for i in range(len(self.q))}

    def system(self, idx):
        """Independent rows of sum x q = - t (scaled)."""
        a = np.vstack([self.q[idx], self.t]).T.astype(float) / 432
        u, s, _ = np.linalg.svd(a, full_matrices=False)
        k = int((s > 1e-8 * s[0]).sum())
        a = u[:, :k].T @ a
        return a[:, :-1], -a[:, -1]

    def feasible(self, idx):
        """Largest min x_i with sum x = 1 + c scaling: every field of idx strictly nonzero."""
        a, b = self.system(idx)
        n = len(idx)
        r = linprog(
            np.r_[np.zeros(n), -1],
            A_eq=np.c_[a, np.zeros(len(a))],
            b_eq=b,
            A_ub=np.c_[-np.eye(n), np.ones(n)],
            b_ub=np.zeros(n),
            bounds=[(0, None)] * n + [(None, 10)],
        )
        return (r.x[-1], r.x[:-1]) if r.status == 0 else (None, None)

    def with_fields(self, must):
        """The largest D-flat set that contains `must`, or None."""
        return self.largest(must)[0]

    def largest(self, must=()):
        a, b = self.system(self.s)
        n = len(self.s)
        big, eps = 1000.0, 1e-3
        pos = {i: k for k, i in enumerate(self.s)}
        rows = [LinearConstraint(np.c_[a, np.zeros_like(a)], b, b)]
        eye = np.eye(n)
        rows.append(LinearConstraint(np.c_[eye, -big * eye], -np.inf, 0))
        rows.append(LinearConstraint(np.c_[eye, -eps * eye], 0, np.inf))
        if self.clash:
            m = np.zeros((len(self.clash), 2 * n))
            for r, (i, j) in enumerate(self.clash):
                m[r, n + pos[i]] = m[r, n + pos[j]] = 1
            rows.append(LinearConstraint(m, -np.inf, 1))
        r = milp(
            np.r_[np.zeros(n), -np.ones(n)],
            constraints=rows,
            integrality=np.r_[np.zeros(n), np.ones(n)],
            bounds=Bounds(
                np.r_[np.zeros(n), [float(i in must) for i in self.s]],
                np.r_[np.full(n, big), np.ones(n)],
            ),
            options={"time_limit": 60},
        )
        if r.x is None:
            return None, r.message
        return [i for i, y in zip(self.s, r.x[n:], strict=True) if y > 0.5], r.message

    def unbroken(self, idx):
        """(rank left, roots left) after the vevs of idx (charges only)."""
        m = self.q[idx].astype(float) @ np.kron(np.eye(4), ct.z.C)
        rk = np.linalg.matrix_rank(m, tol=1e-6 * max(1, np.abs(m).max()))
        left = (np.abs(self.v @ m.T) < 1e-6).all(1).sum()
        return 14 - rk, int(left)

    def ranks(self, idx, kmax, only=None):
        x = zo.Search(self.f, idx, kmax)
        out = {}
        for w, (a, b) in sorted(zo.pair_types(self.f).items(), reverse=True):
            if only and str(w) not in only:
                continue
            order = {}
            for (i, u), (j, v) in itertools.product(enumerate(a), enumerate(b)):
                r = x.lowest((u, v))
                if r:
                    order[i, j] = r[0]
            if w[3] == 0 and w[2] == 1:
                rk = {k: 2 * v for k, v in zo.pairs_by_k(order, len(a), self.f, a, b, kmax).items()}
            else:
                rk = zo.rank_by_k(order, len(a), len(b), kmax)
            out[str(w)] = (min(len(a), len(b)), rk)
        return out

    def full(self, idx, kmax, types):
        r = self.ranks(idx, kmax, types)
        return all(rk and max(rk.values()) == want for want, rk in r.values())

    def exact(self, idx):
        """A rational solution with every x_i > 0: vertex average of the float solution rounded on
        the free columns, solved exactly on the pivots; and the exact check."""
        a = sp.Matrix(self.q[idx].T.tolist())
        b = sp.Matrix([-int(x) for x in self.t])
        m, piv = a.row_join(b).rref()
        assert a.cols not in piv
        _, x = self.feasible(idx)
        free = [k for k in range(len(idx)) if k not in piv]
        y = [Fr(0)] * len(idx)
        for k in free:
            y[k] = Fr(float(x[k])).limit_denominator(1000)
        for r, k in enumerate(piv):
            y[k] = Fr(str(m[r, a.cols])) - sum(Fr(str(m[r, j])) * y[j] for j in free)
        assert min(y) > 0
        z = [sum(y[k] * int(self.q[i][c]) for k, i in enumerate(idx)) for c in range(24)]
        assert all(p == -int(t) for p, t in zip(z, self.t, strict=True))
        return y


def largest(name, kmax=4):
    x = Flat(name)
    print(
        name,
        "singlets",
        len(x.s),
        "root-related pairs",
        len(x.clash),
        "| Tr q norm",
        np.linalg.norm(ct.embed([x.t.tolist()])),
    )
    idx, msg = x.largest()
    print("largest D-flat set:", None if idx is None else len(idx), msg)
    if idx is None:
        return
    print("strictly positive margin", x.feasible(idx)[0], "| (rank, roots) left", x.unbroken(idx))
    for w, r in x.ranks(idx, int(kmax)).items():
        print(" ", w, "needed", r[0], "rank by k", r[1])


def small(name, kmax=4, seeds=6):
    x, kmax = Flat(name), int(kmax)
    start, _ = x.largest()
    best = None
    for seed in range(int(seeds)):
        idx = list(start)
        for i in np.random.default_rng(seed).permutation(start):
            t = [j for j in idx if j != i]
            m, _ = x.feasible(t)
            if m is None or m < 1e-6 or x.unbroken(t) != (4, 8):
                continue
            if x.full(t, kmax, FRACTIONAL[name]):
                idx = t
        print("seed", seed, "fields", len(idx), flush=True)
        if best is None or len(idx) < len(best):
            best = idx
    y = x.exact(best)
    print(name, "small D-flat set", len(best), "| (rank, roots) left", x.unbroken(best))
    for i, v in zip(best, y, strict=True):
        f = x.f.f[i]
        print("  field", i, "sector", f.n, "3R", f.r.tolist(), "|v|^2 (units c)", v)
    res = {}
    for w, r in x.ranks(best, kmax).items():
        print(" ", w, "needed", r[0], "rank by k", r[1])
        res[w] = {"needed": r[0], "rank by k": {str(a): b for a, b in r[1].items()}}
    d = ct.z.data()
    d.setdefault("flat", {})[name] = {
        "fields": [
            [
                *map(int, x.f.f[i].n),
                *x.f.f[i].r.tolist(),
                *x.f.f[i].charge[:6],
                *x.f.f[i].charge[12:],
            ]
            for i in best
        ],
        "|v|^2": [str(v) for v in y],
        "ranks": res,
    }
    p = ct.z.HERE / "data/z3xz6_check.json"
    p.write_text(json.dumps(d, separators=(",", ":")) + "\n", encoding="utf8", newline="\n")


def descend(name, starts=12):
    from scipy.optimize import minimize

    x = Flat(name)
    n, pos = len(x.s), {i: k for k, i in enumerate(x.s)}
    e = ct.embed(x.q[x.s])
    basis = np.linalg.svd(ct.embed(x.q), full_matrices=False)[2][:14]
    car, fi = e @ basis.T, ct.embed([x.t])[0] @ basis.T
    gens = []
    for t in zo.lowering(x.f):
        m = np.zeros((n, n))
        for i, j in t.items():
            if i in pos and j in pos:
                m[pos[j], pos[i]] = 1
        if m.any():
            gens.append(m)
    while True:  # close under commutators: all the positive roots (or their negatives)
        new = [a @ b - b @ a for a, b in itertools.combinations(gens, 2)]
        have = np.array([g.ravel() for g in gens])
        add = []
        for m in new:
            if m.any() and np.linalg.matrix_rank(np.vstack([have, m.ravel()])) > len(have):
                have = np.vstack([have, m.ravel()])
                add.append(m)
        if not add:
            break
        gens += add
    ge = np.array(gens).reshape(-1, n, n)
    print(name, "singlets", n, "positive hidden roots that act", len(ge))

    def cost(z, sgn):
        v = z[:n] + 1j * z[n:]
        d = np.abs(v) ** 2 @ car + sgn * fi
        ev = ge @ v
        o = ev @ v.conj()
        grad = 2 * (car @ d) * v
        grad = grad + np.einsum("a,aij,j->i", o.conj(), ge, v) + np.einsum("a,aji,j->i", o, ge, v)
        return (d @ d) / 2 + (np.abs(o) ** 2).sum() / 2, np.r_[grad.real, grad.imag]

    rng = np.random.default_rng(3)
    z0, w = rng.normal(size=2 * n), rng.normal(size=2 * n)
    num = (cost(z0 + 1e-6 * w, 1)[0] - cost(z0 - 1e-6 * w, 1)[0]) / 2e-6
    assert abs(num - cost(z0, 1)[1] @ w) < 1e-4 * abs(num), (num, cost(z0, 1)[1] @ w)
    for sgn, word in ((1, "physical sign"), (-1, "opposite sign")):
        best = [
            minimize(
                cost,
                2 * rng.normal(size=2 * n),
                args=(sgn,),
                jac=True,
                method="L-BFGS-B",
                options={"maxiter": 5000, "ftol": 1e-15, "gtol": 1e-10},
            ).fun
            for _ in range(int(starts))
        ]
        print(
            "  ",
            word,
            "least |D|^2 / 2 over starts:",
            np.round(min(best), 9),
            "largest",
            np.round(max(best), 9),
            "| without vevs",
            round(fi @ fi / 2, 3),
        )


def cubic(name, kmax=4):
    x, kmax = Flat(name), int(kmax)
    ty = x.f.types()
    c = 1 if (0, 1, 1, 1) in ct.net(ct.total(ct.table(name, x.f.ch, -0.5))) else -1

    def w(*lab):  # labels written for Q = (3bar, 2)_{1/6}: conjugate them when Q is a 3
        return ty.get(tuple(c * a for a in lab), [])

    ops = {
        "Q u H_u": (w(-1, 0, 1, 1), w(1, 0, 0, -4), w(0, 0, -1, 3)),
        "u d d": (w(1, 0, 0, -4), w(-1, 1, 0, 2), w(0, -1, 0, 2)),
        "Q L d": (w(-1, 0, 1, 1), w(0, 0, -1, -3), w(1, 0, 0, 2)),
        "L L e": (w(0, 0, 1, -3), w(0, 0, -1, -3), w(0, 0, 0, 6)),
    }
    sets = {"all singlets": x.s}
    if name == "A6":
        sets["largest D-flat set"] = x.largest()[0]
        d = ct.z.data()["flat"]["A6"]["fields"]
        key = {
            (*map(int, f.n), *f.r.tolist(), *f.charge[:6], *f.charge[12:]): i
            for i, f in enumerate(x.f.f)
        }
        sets["small D-flat set"] = [key[tuple(r)] for r in d]
    for nm, idx in sets.items():
        se = zo.Search(x.f, idx, kmax)
        for op, (a, b, h) in ops.items():
            n, ex = Counter(), None
            for tri in itertools.product(a, b, h):
                r = se.lowest(tri)
                if r:
                    n[r[0]] += 1
                    if ex is None or r[0] < ex[0]:
                        ex = r
            print(
                name,
                nm,
                len(idx),
                "|",
                op,
                "copies",
                [len(a), len(b), len(h)],
                "entries by k",
                dict(sorted(n.items())),
                "example",
                ex,
                flush=True,
            )


def triplet(kmax=8):
    x = Flat("A6")
    idx, _ = x.largest()
    print("largest D-flat set", x.ranks(idx, int(kmax), ["(0, 0, 2, 0)"]))
    se = zo.Search(x.f, x.s, int(kmax))
    a, b = zo.pair_types(x.f)[0, 0, 2, 0]
    rows = {
        tuple(r)
        for k in range(int(kmax))
        for r in se.allowed((a[0], b[0]), se.matches((a[0], b[0]), k))
    }
    print("all monomials up to k =", int(kmax) - 1, len(rows))
    n = 0
    for r in sorted(rows):
        s = sorted(set(map(int, r)))
        clash = [p for p in x.clash if p[0] in s and p[1] in s]
        t = x.with_fields(s) if not clash else None
        n += t is not None
    print("of them inside some D-flat set without root-related vevs:", n)


def certificate(name="B10"):
    """y with y.Tr q > 0 and y.Q >= 0 for the charge Q of every generator of the ring of hidden
    invariants made of singlets: then sum |v|^2 q = - c Tr q has no solution with D = 0."""
    x = Flat(name)
    groups = {}
    for i in x.s:
        groups.setdefault(x.multiplet[i], []).append(i)
    size = {k: len(v) for k, v in groups.items()}
    q = {k: sp.Matrix(x.q[v].sum(0).tolist()) / len(v) for k, v in groups.items()}
    one = [k for k in groups if size[k] == 1]
    two, four, six = ([k for k in groups if size[k] == s] for s in (2, 4, 6))
    assert len(six) == 1 and len(four) == 4 and len(two) == 2
    # highest charges tell 4 from 4bar: same set of weights = same representation
    w = {k: {tuple(sp.Matrix(x.q[i].tolist()) - q[k]) for i in groups[k]} for k in four + two}
    assert w[two[0]] == w[two[1]]
    inv = [(f"singlet {groups[k][0]}", q[k]) for k in one]
    inv += [("2 2", q[two[0]] + q[two[1]]), ("6 6", 2 * q[six[0]])]
    for a, b in itertools.combinations(four, 2):
        if w[a] == w[b]:
            inv.append(("4 6 4", q[a] + q[b] + q[six[0]]))
        else:
            inv.append(("4 4bar", q[a] + q[b]))
    print(
        "generators", len(inv), "| 4, 4bar:", sorted(sum(w[a] == w[b] for b in four) for a in four)
    )
    m = sp.Matrix([list(v) for _, v in inv]) / 24
    t = sp.Matrix([int(a) for a in x.t]) / 24
    fl = np.array(m.tolist(), float)
    r = linprog(
        -np.array(t.tolist(), float).ravel(), A_ub=-fl, b_ub=np.zeros(len(fl)), bounds=(-1, 1)
    )
    tight = [i for i, v in enumerate(fl @ r.x) if v < 1e-7]
    ns = m.extract(tight, list(range(24))).nullspace()
    # directions that see the invariants or Tr q
    cand = [v for v in ns if any(m * v)]
    val = sp.Matrix.hstack(*[m * v for v in cand])
    assert val.rank() == 1, val.rank()
    y = cand[0] * sp.sign(sum(m * cand[0]))
    mv, tv = list(m * y), (t.T * y)[0]
    g = sp.gcd_list([*mv, tv])
    print(
        "y.Q of the invariants (scaled):",
        {n: str(a / g) for (n, _), a in zip(inv, mv, strict=True)},
    )
    print("y.Tr q =", tv / g, "| min y.Q =", min(mv) / g)
    assert min(mv) >= 0 and tv > 0


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf8")
    {
        "largest": largest,
        "small": small,
        "descend": descend,
        "certificate": certificate,
        "cubic": cubic,
        "triplet": triplet,
    }[sys.argv[1]](*sys.argv[2:])
