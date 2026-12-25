# ruff: noqa: E501
r"""Subsets of the gamma-invariant vevs with F = 0 countable at every order and every mass at a known order (task z4r-e16b).

Same integer program as z4r_e16b_count.py with two changes.
  F       an equation is active as soon as charges allow a term at ANY order (integer group and rational cone of the vevs on): supports are added lazily, so the
          final count is an upper bound of the number of equations at all orders;
  masses  the entries of the mass and Yukawa matrices are enumerated with every rule up to KM vevs; rank = matching with those terms only.
Then the strong F condition (Rado / Bernstein): with one random vector in the span of the exponent differences of each active equation (terms up to K vevs)
the vectors must be independent. If not, the set is excluded and the search goes on.
Run: python FILE PHASES.pkl GAMMAS.pkl CLASS INDEX K KM OUT.pkl [NSETS] [any]   (any: masses at any order by charges)
"""

import pickle
import sys
import time

import a2cubed_lattices as al
import numpy as np
import plane_exchange_flat as pf
import plane_exchange_vacuum as pv
from scipy.optimize import linprog
from z4r_e16b_count import RNG, Mass, Terms, extend, guard, minimal, reduced, solve
from z4r_e16b_gamma import load


class Orders:
    """Mass and Yukawa entries: minimal supports with the lowest order of each, all rules, up to KM vevs."""

    def __init__(self, T, M, S, KM):
        self.M, w = M, T.lab[-1]
        ents = sorted({e for _, m, _ in M.blocks for r in m for e in r} | {e for hs in M.yuk.values() for m in hs for r in m for e in r})
        key, tar = {}, {}
        for e in ents:
            t = w - T.lab[list(e)].sum(0)
            t[len(T.w):] %= T.mod
            key[e] = tuple(t.tolist())
            tar[key[e]] = t
        eta = T.d["eta"]
        self.sup = {e: [] for e in ents}
        names = sorted(tar)
        for lo in range(0, len(names), 60):
            r = T.run(S, {k: tar[k] for k in names[lo: lo + 60]}, KM)
            for e in ents:
                if key[e] not in r:
                    continue
                best = self.sup[e]
                for k, z in sorted(r[key[e]].items()):
                    if k + len(e) < 3:
                        continue
                    for m in z.tolist():
                        b = sum(1 << i for i in set(m))
                        if any(c & ~b == 0 for c, _ in best):
                            continue
                        ids = [*e, *(S[p] for p in m)]
                        if (sum(eta[i] for i in ids) - T.d["etaW"]) % 1 == 0 and T.fl.allowed(ids):
                            best.append((b, k))
            guard()

    def order(self, e, mask):
        return min((k for b, k in self.sup[e] if b & ~mask == 0), default=None)

    def table(self, on):
        """Lowest sums of orders: {block: (rank, wanted, orders)}."""
        from scipy.optimize import linear_sum_assignment

        mask, out = sum(1 << i for i in on), {}

        def best(ent, want):
            c = np.array([[100.0 if (o := self.order(e, mask)) is None else o for e in r] for r in ent])
            a, b = linear_sum_assignment(c)
            x = sorted(int(v) for v in c[a, b] if v < 100)[:want]
            return len(x), want, x

        for name, ent, want in self.M.blocks:
            out[name] = best(ent, want)
        for name, hs in self.M.yuk.items():
            out[name] = max((best(m, 3) for m in hs), key=lambda r: (r[0], -sum(r[2])))
        return out

    def fail(self, on):
        return [k for k, v in self.table(on).items() if v[0] < v[1]]


class AllOrders:
    """Is X fed at some order by the vevs `on`? Support of a rational solution, or None."""

    def __init__(self, st, S, tensor):
        self.st, self.S, self.no, self.tensor = st, S, {}, tensor

    def support(self, x, on):
        s = frozenset(on)
        if any(s <= z for z in self.no.get(x, [])):
            return None
        idx = [self.S[i] for i in on]
        t = np.array(pf.W) - self.st.full.lab[x]
        if pf.inside(self.st.full.group(idx), t):
            c = self.st.full.cone(idx)
            up = {}
            if x in self.tensor:                               # needs at least two fields with weight under the hidden SU(2)
                up = {"A_ub": np.array([[-float(k < len(idx) and idx[k] in self.tensor[x]) for k in range(c.shape[1])]]), "b_ub": [-2.0]}
            r = linprog(np.concatenate([np.ones(len(idx)), np.zeros(c.shape[1] - len(idx))]), A_eq=c[:33], b_eq=np.array(t[:33], float), method="highs-ds", **up)
            if r.status == 0:
                return on                                      # the group condition needs the whole set: the full set is a safe support
        self.no.setdefault(x, []).append(s)
        return None


def strong(eq, on, deg=99):
    """(number of active equations, rank with one random vector per equation) with the terms up to deg vevs."""
    son, vec = set(on), []
    for v in eq.values():
        ms = [m for k, z in v.items() if k <= deg for m in z if set(m) <= son]
        if not ms:
            continue
        e = np.array([np.bincount(m, minlength=30) for m in ms], float)
        d = e[1:] - e[0]
        vec.append(RNG.standard_normal(len(d)) @ d if len(d) else np.zeros(30))
    return len(vec), int(np.linalg.matrix_rank(np.array(vec), 1e-7)) if vec else 0


def main(phases, gam, cls, index, K, KM, out, nsets="6", anyorder=""):
    d, fl, act = load(phases)
    st, t0 = pf.Study(act, pv.Labels(act)), time.time()
    g = [x for x in pickle.load(open(gam, "rb"))["gammas"] if x["class"] == cls][int(index)]
    S, X, T, K, KM = g["S"], g["X"], Terms(d, fl), int(K), int(KM)
    M = Mass(st, g["y"])
    eq = T.equations(S, X, K)
    sup = {x: minimal(eq[x]) for x in X}
    q, tr, k = reduced(d, S)
    O, A = Orders(T, M, S, KM), AllOrders(st, S, T.tensor)
    n = len(S)
    if anyorder:                                               # masses by charges at any order: a lower bound of the excess
        O.fail = lambda s: M.fail([S[i] for i in s])
    print("gamma", index, "light", g["light"], "vevs", n, "equations", len(X), "| masses with all vevs on, up to", KM, O.table(range(n)), f"{time.time() - t0:.0f} s {al.memory():.0f} MB", flush=True)
    if O.fail(range(n)):
        print("  not all masses up to this order")
        return
    cuts, rc, forbid, good, steps = [], [], [], [], 0
    while len(good) < int(nsets) and time.time() - t0 < 500:
        steps += 1
        r = solve(q, tr, sup, 0, cuts, rc, forbid=forbid, limit=200)
        if r is None or r[0] == "time":
            print("  integer program:", "no further set" if r is None else r, flush=True)
            break
        ex, on, ac, status, bound = r
        if ex > 0:
            print("  least excess at all orders is positive:", ex, "bound", bound, "vevs", len(on), flush=True)
            break
        rk = lambda s: np.linalg.matrix_rank(q[s], 1e-8) < k  # noqa: E731
        if rk(on):
            m = extend(rk, on, range(n))
            rc.append([i for i in range(n) if i not in m])
            continue
        why = O.fail(on)
        if why:
            for _ in range(3):
                m = extend(lambda s: bool(O.fail(s)), on, RNG.permutation(n).tolist())
                c = [i for i in range(n) if i not in m]
                if c not in cuts:
                    cuts.append(c)
            continue
        new = [(x, s) for x in X if x not in ac and (s := A.support(x, on))]
        if new:
            for x, s in new:
                # shrink the support while the charges still allow a term
                s = list(s)
                for i in list(s):
                    z = [j for j in s if j != i]
                    if len(z) > 1 and A.support(x, z):
                        s = z
                sup[x].append(tuple(s))
            continue
        forbid.append(on)
        na, rank = strong(eq, on)
        t = O.table(on)
        rec = {"on": [S[i] for i in on], "excess": ex, "active": ac, "finite": na, "strong rank": rank, "orders": t}
        print(f"  set {len(forbid)}: vevs {len(on)} equations (all orders) {len(ac)} up to {K} vevs {na} strong rank {rank} excess {ex}", {a: b[2] for a, b in t.items()}, rec["on"], f"| cuts {len(cuts)} {time.time() - t0:.0f} s", flush=True)
        if rank == na and na == len(ac):
            good.append(rec)
        if len(forbid) > 40:
            break
        guard()
    print("steps", steps, "sets that pass everything", len(good), f"{al.memory():.0f} MB {time.time() - t0:.0f} s")
    pickle.dump({"S": S, "X": X, "y": g["y"], "light": g["light"], "eq": eq, "good": good, "K": K, "KM": KM, "orders": O.sup}, open(out, "wb"))


if __name__ == "__main__":
    main(*sys.argv[1:])
