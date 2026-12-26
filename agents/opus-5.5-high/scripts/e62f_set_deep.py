# ruff: noqa: E501
"""Orders beyond the term lists for one set of vevs (task e62f-set): the least number of vevs of the set that completes given fields to an allowed term, any order.

Integer programme (HiGHS) with rules G, S, R, P; the answer is checked again with whole numbers, rule N and the hidden tensors (refused answers are cut and the search goes on).
`cone`: whole-number covector y with y.(label of every vev) >= 0 and < for the wanted term proves that no product exists at any order; else an exact product is the proof that one does.
Run: python FILE LABELS.pkl TERMS.pkl CHAR DEGREE SETS.jsonl OUT.jsonl
"""

import json
import sys

import numpy as np
from e62f_set_rules import guard, memory
from e62f_set_search import ONE, Problem
from scipy.optimize import Bounds, LinearConstraint, linprog, milp


def kernel(a):
    """Basis (rows) of all whole-number x with a x = 0, by unimodular column operations."""
    n = len(a[0])
    m = [[int(a[i][j]) for i in range(len(a))] + [int(j == k) for k in range(n)] for j in range(n)]  # row j = column j of a, then the identity
    top = 0
    for i in range(len(a)):
        while True:
            nz = [j for j in range(top, n) if m[j][i]]
            if not nz:
                break
            j = min(nz, key=lambda j: abs(m[j][i]))
            m[top], m[j] = m[j], m[top]
            if len(nz) == 1:
                top += 1
                break
            for k in range(top + 1, n):
                if f := m[k][i] // m[top][i]:
                    m[k] = [x - f * y for x, y in zip(m[k], m[top], strict=True)]
    return [r[len(a) :] for r in m[top:]]


def member(rows, c):
    """Is c a whole-number combination of the rows? (echelon form)"""
    rows, c = [list(r) for r in rows if any(r)], list(c)
    for i in range(len(c)):
        while True:
            nz = [r for r in rows if r[i]]
            if len(nz) < 2:
                break
            p = min(nz, key=lambda r: abs(r[i]))
            for r in nz:
                if r is not p:
                    f = r[i] // p[i]
                    r[:] = [x - f * y for x, y in zip(r, p, strict=True)]
        if nz:
            p = nz[0]
            if c[i] % p[i]:
                return False
            f = c[i] // p[i]
            c = [x - f * y for x, y in zip(c, p, strict=True)]
            rows = [r for r in rows if r is not p and any(r)]
        elif c[i]:
            return False
    return True


def closed(c, half, on, q, off=None):
    """True: proof that no product of the fields ON, of any order, is an allowed term of W. False: the necessary congruences can be solved.

    T = fields that occur in a neutral product with powers >= 0 (linear programme, floating point). On the lattice of neutral whole-number vectors of T the rules S, G, R, P are
    With OFF (a field that is not on; the last column of q): the same for terms linear in it, that is for its equation F = 0 at any order.
    congruences; the half turn is one more if it fixes every vector of that lattice. Whole numbers from there on. Inequalities, rule N and hidden tensors are not used."""
    on = list(on) + ([] if off is None else [off])
    n = len(on)
    r = linprog(np.r_[np.zeros(n), -np.ones(n)], A_ub=np.hstack([-np.eye(n), np.eye(n)]), b_ub=np.zeros(n), A_eq=np.hstack([q, np.zeros_like(q)]), b_eq=np.zeros(len(q)), bounds=[(0, None)] * n + [(0, 1)] * n)
    assert r.status == 0, r.message
    t = [j for j, z in zip(on, r.x[n:], strict=True) if z > 1e-6]
    if not t or off is not None and off not in t:
        return True
    ker = kernel([list(map(int, x)) for x in c.p[t].T if x.any()])
    ur, rb, pr, g = int(c.d["UR"]), c.r[t].tolist(), c.pr[t].tolist(), c.g[t].tolist()
    k = 6 * ur  # all functionals times 6 ur
    fun, mod, goal = [], [], []

    def need(f, m, z):
        fun.append(f)
        mod.append(m)
        goal.append(z)
    need([x[0] for x in g], 6, 0)
    need([x[1] for x in g], 3, 0)
    for i in range(3):
        need([x[i] for x in rb], 6, 0)
    need([x[4] for x in pr], ur, 0)
    need([x[5] for x in pr], ur, 0)
    need([-ur * x[2] + 6 * (y[4] + y[5]) for x, y in zip(rb, pr, strict=True)], 3 * k, k)
    for i in (0, 1):
        need([y[2 * i] + y[2 * i + 1] for y in pr], ur, 0)
        need([-ur * x[i] - 6 * (y[2 * i] + y[2 * i + 1]) for x, y in zip(rb, pr, strict=True)], 3 * k, k)
    if off is not None:
        need([int(j == off) for j in t], 0, 1)  # exactly once
    at = {c.of[j]: i for i, j in enumerate(t)}
    for *_, w, den, img, ph in half.acts if half else ():
        to = [at.get(int(img[c.of[j]]), -1) for j in t]
        if all(all((x[to[i]] if to[i] >= 0 else 0) == x[i] for i in range(len(t))) for x in ker):
            need([int(ph[c.of[j]]) for j in t], den, w)
    rows = [[sum(a * b for a, b in zip(f, x, strict=True)) for f in fun] for x in ker]
    rows += [[m if i == j else 0 for j in range(len(mod))] for i, m in enumerate(mod)]
    return not member(rows, goal)


class Deep:
    def __init__(self, c, on, half=None):
        """on: positions of the fields that are on."""
        self.half = half
        self.c, self.on = c, list(on)
        p = c.p[self.on]
        piv, base = [], np.zeros((0, len(c.p)))
        for j in range(22):  # independent charge columns, whole numbers kept
            b = np.vstack([base, c.p[:, j].astype(float)])
            if np.linalg.matrix_rank(b, tol=1e-6) > len(base):
                base, piv = b, [*piv, j]
        self.piv = piv
        n = len(self.on)
        self.n, ur = n, c.d["UR"]
        # unknowns: n vevs; k6, k3 for S; m1..m3; n1, n2, n3 of plane 3; n3 of planes 1 and 2
        self.extra = 2 + 3 + 3 + 2
        rows = []
        for j in piv:
            rows.append(([*p[:, j]], [0] * 10, lambda f, j=j: -c.p[f, j].sum()))
        rows.append(([*c.g[self.on, 0]], [-6, 0, *[0] * 8], lambda f: -c.g[f, 0].sum()))
        rows.append(([*c.g[self.on, 1]], [0, -3, *[0] * 8], lambda f: -c.g[f, 1].sum()))
        for i in range(3):
            e = [0] * 10
            e[2 + i] = 6
            rows.append(([*c.r[self.on, i]], e, lambda f, i=i: -6 - c.r[f, i].sum()))
        rows.append(([0] * n, [0, 0, 0, 0, -1, 1, 1, 1, 0, 0], lambda f: 0))
        rows.append(([*c.pr[self.on, 4]], [0, 0, 0, 0, 0, ur, 0, -ur, 0, 0], lambda f: -c.pr[f, 4].sum()))
        rows.append(([*c.pr[self.on, 5]], [0, 0, 0, 0, 0, 0, ur, -ur, 0, 0], lambda f: -c.pr[f, 5].sum()))
        for i in (0, 1):  # x1 + x2 = ur (m - 3 n3)
            e = [0] * 10
            e[2 + i], e[8 + i] = -ur, 3 * ur
            rows.append(([*(c.pr[self.on, 2 * i] + c.pr[self.on, 2 * i + 1])], e, lambda f, i=i: -(c.pr[f, 2 * i] + c.pr[f, 2 * i + 1]).sum()))
        self.a = np.array([[*a, *e] for a, e, _ in rows], float)
        self.goal = [g for *_, g in rows]
        cut = np.zeros((2, n + 10))
        cut[0, n + 2], cut[0, n + 8], cut[1, n + 3], cut[1, n + 9] = 1, -1, 1, -1
        self.cut = LinearConstraint(cut, 0, np.inf)

    def least(self, f, floor=0, seconds=20, tries=12):
        """(number of vevs, {field: power}) or None (no product at any order) or "time" / "refused"."""
        f = list(f)
        b = np.array([g(f) for g in self.goal], float)
        w = np.r_[np.ones(self.n), np.zeros(10)]
        cons = [LinearConstraint(self.a, b - 1e-6, b + 1e-6), self.cut]
        lo, hi = np.r_[np.zeros(self.n), -200, -200, np.zeros(8)], np.r_[np.full(self.n, 40), np.full(10, 200)]
        rng = np.random.default_rng(0)
        for k in range(tries):
            z = milp(w + (np.r_[rng.uniform(0, 0.02, self.n), np.zeros(10)] if k else 0), integrality=np.ones(self.n + 10), bounds=Bounds(lo, hi), constraints=[*cons, LinearConstraint(np.r_[np.ones(self.n), np.zeros(10)], floor, 60)], options={"time_limit": seconds})
            if z.x is None:
                return None if z.status == 2 else "time"
            x = np.rint(z.x[: self.n]).astype(int)
            t = [self.on[i] for i in np.repeat(np.arange(self.n), x)]
            assert z.status == 0, z.message
            if self.fine([*f, *t]):
                return int(x.sum()), {self.c.name[self.on[i]]: int(x[i]) for i in np.flatnonzero(x)}
        return "refused"

    def term(self, seconds=5, nodes=300, parts=12):
        """A term of W with the fields that are on: (number of vevs, {field: power}); None: no term at any order; or "time" / "refused".
        Only the explicit product is used as a proof by the tree; small limits on purpose.

        The half turn is part of the programme. If an answer x is forbidden because action g maps it to itself with the wrong phase, the search splits in: x = g x with the right phase
        (a congruence), or x_a > x_(g a) for one field a. The split is complete, so None is the answer of the programmes for all products."""
        c, n = self.c, self.n
        at = {c.of[j]: i for i, j in enumerate(self.on)}
        b = np.array([g(()) for g in self.goal], float)
        acts = []
        for *_, w, den, img, ph in self.half.acts if self.half else ():
            to = [at.get(int(img[c.of[j]]), -1) for j in self.on]
            acts.append((to, [int(ph[c.of[j]]) for j in self.on], w, den))
        na = len(acts)
        wide = n + 10 + na
        base = np.hstack([self.a, np.zeros((len(b), na))])
        cut = np.hstack([self.cut.A, np.zeros((2, na))])
        lo, hi = np.r_[np.zeros(n), -200, -200, np.zeros(8), np.full(na, -4000)], np.r_[np.full(n, 40), np.full(10, 200), np.full(na, 4000)]
        cost = np.r_[np.ones(n), np.zeros(10 + na)]
        todo, bad = [([], [])], None  # equalities (row, value), inequalities row >= 1
        while todo:
            parts -= 1
            if parts < 0:
                return "time"
            eq, ge = todo.pop()
            cons = [LinearConstraint(base, b - 1e-6, b + 1e-6), LinearConstraint(cut, 0, np.inf), LinearConstraint(cost, 1, np.inf)]
            if eq:
                v = np.array([x[1] for x in eq], float)
                cons.append(LinearConstraint(np.array([x[0] for x in eq], float), v - 1e-6, v + 1e-6))
            if ge:
                cons.append(LinearConstraint(np.array(ge, float), 1 - 1e-6, np.inf))
            z = milp(cost, integrality=np.ones(wide), bounds=Bounds(lo, hi), constraints=cons, options={"time_limit": seconds, "node_limit": nodes, "mip_rel_gap": 0.3})
            if z.x is None:
                if z.status != 2:
                    bad = "time"
                continue
            x = np.rint(z.x[:n]).astype(int)
            t = [self.on[i] for i in np.repeat(np.arange(n), x)]
            if self.fine(t):
                return int(x.sum()), {c.name[self.on[i]]: int(x[i]) for i in np.flatnonzero(x)}
            for k, (to, ph, w, den) in enumerate(acts):  # noqa: B007  k is used below
                same = all(to[i] >= 0 and x[to[i]] == x[i] for i in np.flatnonzero(x))
                if same and (int(np.dot(ph, x)) - w) % den:
                    break
            else:
                bad = "refused"
                continue
            split, fix = [], []
            for i in range(n):
                r = np.zeros(wide)
                r[i] += 1
                if to[i] >= 0:
                    r[to[i]] -= 1
                if r.any():
                    split.append((eq, [*ge, r]))
                    fix.append((r, 0))
            r = np.zeros(wide)
            r[:n], r[n + 10 + k] = ph, -den
            todo += [*split, ([*eq, *fix, (r, w)], ge)]  # the congruence first
        return bad

    def fine(self, t):
        """All rules with whole numbers. False too if the hidden tensor is too large to be looked at (then nothing is proved)."""
        c = self.c
        big = [c.d["mult"][c.comp[j][0]]["hid"] for j in t]
        if any(sum(any(h[k]) for h in big) > (8 if len(c.d["factors"][k]["simple"]) > 1 else 10) for k in range(len(big[0]))) or not c.allowed(t):
            return False
        if self.half and all(j in c.of for j in t):
            r = np.array([c.of[j] for j in t])
            if not len(self.half.keep(self.half.sign((), r), r[None])):
                return False
        return c.product(t)

def main(labels, terms, char, deg, sets, out):
    guard()
    p = Problem(labels, terms, int(char), int(deg))
    c = p.c
    for line in open(sets, encoding="utf8"):
        r = json.loads(line)
        if r["char"] != int(char) or not (r.get("set") or r.get("names")) or r["deg"] != int(deg):
            continue
        names = r.get("set") or r["names"]
        on = [p.pos(x) for x in names]
        d = Deep(c, on)
        s = np.uint64(sum(1 << c.of[j] for j in on))
        z = {"char": int(char), "deg": int(deg), "set": names, "term of W with all fields on": d.least(())}
        print("W", z["term of W with all fields on"], flush=True)
        have = set(p.bz[((p.bm & ~s) == 0) & ~p.bits(s)[p.bz]].tolist())
        z["other F equations"] = {c.name[c.v[i]]: d.least((c.v[i],)) for i in range(p.n) if not (s >> np.uint64(i)) & ONE and i not in have}
        print("F", z["other F equations"], flush=True)
        z["H L"] = {f"{c.name[a]} {c.name[b]}": d.least((a, b)) for a in p.h1 for b in p.l2}
        print("HL", z["H L"], f"{memory():.0f} MB", flush=True)
        with open(out, "a", encoding="utf8", newline="\n") as h:
            h.write(json.dumps(z) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
