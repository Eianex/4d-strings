# ruff: noqa: B023, E501, E741
r"""Complete search: is there ANY subset of the gamma-invariant vevs with (F equations) <= (flat directions)? (task z4r-e16b)

Same conditions as z4r_e16b_sets.py, but the main program is a complete tree over all subsets (z4r_e16b_enum.cs) and every condition is added lazily
as an exact cut, so no floating-point integer program and no lower or upper bound on |v|^2 decides anything:
  D = 0     strictly positive solution for the vevs on; if there is none, a covector y (y.q >= 0 on the set) gives "vev i on => some vev with y.q < 0 on";
  rank 11, masses of all extra pairs, Yukawa ranks 3: a vev outside a maximal failing set is needed (monotone conditions);
  F         table up to K vevs, then real terms with at most TOP vevs found by an integer program.
KM = 0: masses at any order by charges (optimistic); KM > 0: masses with at most KM vevs and every rule.
  strong  F conditions (Bernstein, Rado): a group J of active equations whose exponent differences span fewer than |J| dimensions has no common zero with every vev on for
          generic coefficients. The spans are those of the rational polytopes of all terms with at most TOP vevs (larger than the true ones), or of the real terms if TOP <= K. The cut removes the
          whole interval from the vevs that switch J on to the largest set where J still spans too little.
The first round with a set that survives everything ends the search.
Run: python FILE PHASES.pkl GAMMAS.pkl CLASS INDEX K KM TOP ENUM.exe OUT.pkl [SECONDS] [EXCESS]
"""

import pickle
import subprocess
import sys
import time

import a2cubed_lattices as al
import numpy as np
import plane_exchange_flat as pf
import plane_exchange_vacuum as pv
from scipy.optimize import linprog
from z4r_e16b_count import RNG, Mass, Terms, extend, guard, minimal, reduced
from z4r_e16b_gamma import load
from z4r_e16b_sets import AllOrders, Orders, strong


def bits(s):
    return sum(1 << int(i) for i in s)


def flat_cut(Q, tr, on):
    """None if x > 0 on all of `on` solves x.Q = -tr; else (trigger list, helpers): any trigger on needs a helper on. Exact integers check y."""
    m, n = Q[on].astype(float), len(on)
    sc = np.abs(Q).max()
    t = tr.astype(float) / np.abs(tr).max()
    r = linprog(np.r_[np.zeros(n), -1], A_ub=np.hstack([-np.eye(n), np.ones((n, 1))]), b_ub=np.zeros(n), A_eq=np.hstack([m.T / sc, np.zeros((Q.shape[1], 1))]), b_eq=-t,
                bounds=[(0, None)] * n + [(None, 1)], method="highs")
    if r.status == 0 and r.x[-1] > 1e-9:
        return None
    # y.q_i >= 0 on the set, y.tr >= 0, sum of all > 0  (then sum x_i y.q_i = - y.tr is impossible with every x_i > 0)
    a = np.vstack([m / sc, t[None]])
    r = linprog(-a.sum(0), A_ub=-a, b_ub=np.zeros(n + 1), bounds=(-1, 1), method="highs-ds")
    assert r.status == 0 and r.fun < -1e-7, "no covector"
    y = r.x
    v = np.r_[Q.astype(float) / sc @ y, t @ y]
    help_ = [i for i in range(len(Q)) if v[i] < -1e-9]
    trig = [i for i in on if v[i] > 1e-7]
    assert not set(help_) & set(on)
    return ("always" if v[-1] > 1e-7 else trig), help_


class Hull:
    """Span of the exponent differences of the terms of an F equation: affine hull of {k >= 0, labels right, at most TOP vevs}, by linear programs."""

    def __init__(self, st, S, top):
        self.full, self.S, self.top, self.memo = st.full, S, top, {}

    def span(self, x, on):
        key = x, tuple(on)
        if key in self.memo:
            return self.memo[key]
        idx = [self.S[i] for i in on]
        c = self.full.cone(idx)[:33]
        t = np.array((np.array(pf.W) - self.full.lab[x])[:33], float)
        n, N = len(idx), c.shape[1]
        up = np.array([[1.0] * n + [0.0] * (N - n)])
        pts, basis, closed = [], np.zeros((0, n)), 0
        while closed < 2 and len(basis) < n:
            v = RNG.standard_normal(n)
            v -= basis.T @ (basis @ v)
            v /= np.abs(v).max()
            ends = []
            for sg in (1, -1):
                r = linprog(np.r_[sg * v, np.zeros(N - n)], A_eq=c, b_eq=t, A_ub=up, b_ub=[self.top], bounds=(0, 5000), method="highs-ds")
                assert r.status == 0, r.message
                ends.append(r.x[:n])
            w = ends[1] - ends[0]
            if abs(w @ v) < 1e-6:
                closed += 1
                continue
            w -= basis.T @ (basis @ w)
            basis = np.vstack([basis, w / np.linalg.norm(w)])
            pts.append(ends)
        z = np.zeros((len(basis), len(self.S)))
        z[:, on] = basis
        self.memo[key] = z
        if len(self.memo) > 20000:
            self.memo.clear()
        return z

    def dim(self, J, on):
        return int(np.linalg.matrix_rank(np.vstack([self.span(x, on) for x in J]), 1e-7))


class Table(Hull):
    """The same span from the real terms of the table: exact when TOP <= K."""

    def __init__(self, eq, S, top):
        self.eq, self.S, self.top = eq, S, top

    def span(self, x, on):
        son = set(on)
        ms = [m for k, z in self.eq[x].items() if k <= self.top for m in z if set(m) <= son]
        e = np.array([np.bincount(m, minlength=len(self.S)) for m in ms], float)
        e = e[1:] - e[0]
        if not len(e):
            return e
        u, s, vh = np.linalg.svd(e, full_matrices=False)
        return vh[s > 1e-8]


def strong_all(H, active, on):
    """A group of equations whose spans together have fewer dimensions than equations, or None."""
    sp = {x: H.span(x, on) for x in active}
    for x in active:
        if not len(sp[x]):
            return [x]
    m = np.array([RNG.standard_normal(len(sp[x])) @ sp[x] for x in active])
    u, s, vh = np.linalg.svd(m.T, full_matrices=True)
    r = int((s > 1e-8).sum())
    if r == len(active):
        return None
    left = list(range(len(active)))                            # a circuit: remove equations while the rest stays dependent
    for i in list(left):
        rest = [j for j in left if j != i]
        if np.linalg.matrix_rank(m[rest], 1e-8) < len(rest):
            left = rest
    J = [active[i] for i in left]
    assert H.dim(J, on) < len(J)
    return J


def main(phases, gam, cls, index, K, KM, top, exe, out, seconds="3000", limit="0"):
    d, fl, act = load(phases)
    st, t0 = pf.Study(act, pv.Labels(act)), time.time()
    g = [x for x in pickle.load(open(gam, "rb"))["gammas"] if x["class"] == cls][int(index)]
    S, X, T, K, KM = g["S"], g["X"], Terms(d, fl), int(K), int(KM)
    M, n = Mass(st, g["y"]), len(S)
    eq = T.equations(S, X, K)
    sup = {x: minimal(eq[x]) for x in X}
    q, _, k = reduced(d, S)
    Q, tr = d["q"][S], d["q"].sum(0)
    A = AllOrders(st, S, T.tensor, float(top))
    O = Orders(T, M, S, KM) if KM else None
    fail = (lambda s: bool(O.fail(s))) if KM else (lambda s: M.fail([S[i] for i in s]) is not None)
    print("gamma", index, g["class"], "allowed", g["allowed"], "light", g["light"], "vevs", n, "equations", len(X), "table to", K, "masses to", KM or "any order", "terms to", top, flush=True)
    if fail(range(n)):
        print("  RESULT: not all masses even with every vev on", M.fail(S) if not KM else O.table(range(n)))
        return
    p = subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
    hits, imp, good, rounds, stat = set(), set(), [], 0, {"flat": 0, "rank": 0, "mass": 0, "term": 0, "strong": 0}
    res, kinds, H = "time", {}, Hull(st, S, float(top)) if float(top) > K else Table(eq, S, float(top))
    # order of the vevs in the tree: those in most supports first
    w = np.zeros(n)
    for v in sup.values():
        for s in v:
            w[list(s)] += 1 / len(s) ** 2
    pos = np.argsort(np.argsort(-w, kind="stable"), kind="stable")
    put = lambda s: sum(1 << int(pos[i]) for i in s)  # noqa: E731
    back = np.argsort(pos)
    while time.time() - t0 < float(seconds):
        rounds += 1
        lim = int(limit) - k
        lines = [f"{n} {lim} 60 {len(X)}", *(" ".join(["0", *(str(put(s)) for s in sup[x])]) for x in X), " ".join(["0", *(str(put(s)) for s in hits)]),
                 " ".join(["0", *(f"{put(i)} {put(h)}" for i, h in imp)])]
        p.stdin.write("\n".join(lines) + "\n")
        p.stdin.flush()
        sols = []
        while not (z := p.stdout.readline()).startswith("end"):
            assert z, "enumerator stopped"
            sols.append(sorted(int(back[j]) for j in range(n) if int(z) >> j & 1))
        if not rounds % 20 or not sols:
            print(f"   round {rounds} solutions {len(sols)} tree nodes {z.split()[1]} cuts {stat} {time.time() - t0:.0f} s {al.memory():.0f} MB", flush=True)
        if not sols:
            res = "complete"
            break
        for j in RNG.permutation(len(sols)):
            on = sols[j]
            son = set(on)
            if any(not set(h) & son for h in hits) or any(set(i) <= son and not set(h) & son for i, h in imp):
                continue
            c = flat_cut(Q, tr, on)
            if c:
                stat["flat"] += 1
                if c[0] == "always":
                    hits.add(tuple(c[1]))
                else:
                    imp |= {((i,), tuple(c[1])) for i in c[0]}
                continue
            rk = lambda s: np.linalg.matrix_rank(q[s], 1e-8) < k  # noqa: E731
            if rk(on):
                stat["rank"] += 1
                m = extend(rk, on, range(n))
                hits.add(tuple(i for i in range(n) if i not in m))
                continue
            if fail(on):
                stat["mass"] += 1
                for _ in range(6):
                    m = extend(fail, on, RNG.permutation(n).tolist())
                    hits.add(tuple(i for i in range(n) if i not in m))
                continue
            ac = [x for x in X if any(set(s) <= son for s in sup[x])]
            new = [(x, s) for x in X if x not in ac and (s := A.support(x, on))]
            for x, s in new:
                stat["term"] += 1
                sup[x] = [z for z in sup[x] if not set(s) <= set(z)] + [tuple(s)]
            if len(ac) + len(new) - len(on) + k > int(limit):
                continue
            act_ = [*ac, *(x for x, _ in new)]
            J = strong_all(H, act_, on)
            if J:
                stat["strong"] += 1
                son2 = set(on)
                T_ = set()
                for x in J:                                    # smallest support that switches each equation of J on
                    T_ |= set(min((z for z in sup[x] if set(z) <= son), key=lambda z: len(set(z) - T_)))
                for i in RNG.permutation(n).tolist():          # largest set where J still spans too little
                    if i not in son2 and H.dim(J, sorted(son2 | {i})) < len(J):
                        son2.add(i)
                imp.add((tuple(sorted(T_)), tuple(i for i in range(n) if i not in son2)))
                kinds[len(J)] = kinds.get(len(J), 0) + 1
                continue
            na, rank = strong(eq, on)
            rec = {"on": [S[i] for i in on], "active": [*ac, *(x for x, _ in new)], "excess": len(ac) + len(new) - len(on) + k, "table": na, "strong rank": rank, "orders": O.table(on) if KM else None}
            good.append(rec)
            if len(good) <= 12:
                print("   SURVIVES:", {a: b if a != "orders" or b is None else {u: v[2] for u, v in b.items()} for a, b in rec.items()}, flush=True)
            res = "found"
        if res == "found":
            break
        guard()
    p.stdin.close()
    print(f"  RESULT {res}: excess <= {limit}:", "no subset" if res == "complete" else f"{len(good)} survive", f"| rounds {rounds} {stat} strong groups by size {kinds} largest term used {max((v[0] for v in A.log.values()), default=0)} vevs | {time.time() - t0:.0f} s {al.memory():.0f} MB", flush=True)
    pickle.dump({"S": S, "X": X, "y": g["y"], "light": g["light"], "eq": eq, "good": good, "result": res, "sup": sup, "hits": hits, "imp": imp, "terms": A.log}, open(out, "wb"))


if __name__ == "__main__":
    main(*sys.argv[1:])
