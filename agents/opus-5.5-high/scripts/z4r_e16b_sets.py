# ruff: noqa: B023, E501, E741
r"""Subsets of the gamma-invariant vevs with F = 0 countable at every order and every mass at a known order (task z4r-e16b).

Same integer program as z4r_e16b_count.py with two changes.
  F       an equation is active as soon as it has a real term with at most TOP vevs (default 99) among the vevs on; terms are found by an integer program and added lazily;
  masses  the entries of the mass and Yukawa matrices are enumerated with every rule up to KM vevs; rank = matching with those terms only.
Then the strong F condition (Rado / Bernstein): with one random vector in the span of the exponent differences of each active equation (terms up to K vevs)
the vectors must be independent. If not, the set is excluded and the search goes on.
Run: python FILE PHASES.pkl GAMMAS.pkl CLASS INDEX K KM OUT.pkl [NSETS] [TOP] [any]   (any: masses at any order by charges; nod: also without D = 0, a lower bound)
"""

import pickle
import sys
import time

import a2cubed_lattices as al
import numpy as np
import plane_exchange_flat as pf
import plane_exchange_vacuum as pv
from scipy.optimize import Bounds, LinearConstraint, milp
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
    """Term with fewest distinct vevs in the F equation of X with the vevs `on`: an actual monomial (integer program with charges, sectors, H-momentum,
    right momentum and half turn), so an equation counted as active has a real term. None if there is none with at most `top` vevs."""

    def __init__(self, st, S, tensor, top):
        self.st, self.S, self.no, self.tensor, self.top, self.log = st, S, {}, tensor, top, {}

    def support(self, x, on):
        s = frozenset(on)
        if any(s <= z for z in self.no.get(x, [])):
            return None
        idx, full = [self.S[i] for i in on], self.st.full
        t = np.array(pf.W) - full.lab[x]
        r = None
        if pf.inside(full.group(idx), t) and pf.lp(full.cone(idx), t):
            c = np.array([*(full.lab[i] for i in idx), *(-p for p in full.pic), *full.rel], float).T
            nc, n = c.shape[1], len(idx)
            twist = [float(k < n and self.st.fl.f[idx[k]].n[0] % 2) for k in range(nc)]
            rows, lo, hi = [c, np.array([[1.0] * n + [0.0] * (nc - n)])], [*t, 2], [*t, self.top]
            if not self.st.fl.f[x].n[0] % 2:                    # two twist fields: then the N rule is empty
                rows.append(np.array([twist]))
                lo, hi = [*lo, 2], [*hi, np.inf]
            if x in self.tensor:
                rows.append(np.array([[float(k < n and idx[k] in self.tensor[x]) for k in range(nc)]]))
                lo, hi = [*lo, 2], [*hi, np.inf]
            free = len(full.rel)
            # fewest distinct vevs (binary b_i, k_i <= 60 b_i): the strongest cut of the main program; ties by degree
            m0 = np.vstack(rows)
            big = np.vstack([np.hstack([m0, np.zeros((len(m0), n))]), np.hstack([np.eye(n), np.zeros((n, nc - n)), -60 * np.eye(n)])])
            r = milp(np.array([0.002] * n + [0.0] * (nc - n) + [1.0] * n), constraints=LinearConstraint(big, [*lo, *[-np.inf] * n], [*hi, *[0] * n]), integrality=np.ones(nc + n),
                     bounds=Bounds(np.array([0.0] * (nc - free) + [-200.0] * free + [0.0] * n), np.array([60.0] * n + [200.0] * (nc - n) + [1.0] * n)), options={"time_limit": 60, "mip_rel_gap": 0.05})
            if r.status not in (0, 2):
                print("   undecided term", x, r.message, flush=True)
            if r.x is not None:
                k = np.round(r.x[:nc]).astype(int)
                assert np.array_equal((c.astype(int) @ k), t), "not a solution"
                m = [i for i in range(n) if k[i]]
                self.log[x, tuple(on[i] for i in m)] = int(k[:n].sum()), {idx[i]: int(k[i]) for i in m}
                return [on[i] for i in m]
        self.no.setdefault(x, []).append(s)
        return None


def strong(eq, on, deg=99):
    """(number of active equations, rank with one random vector per equation) with the terms up to deg vevs."""
    son, vec = set(on), []
    for v in eq.values():
        ms = [m for k, z in v.items() if k <= deg for m in z if set(m) <= son]
        if not ms:
            continue
        e = np.array([np.bincount(m, minlength=64) for m in ms], float)
        d = e[1:] - e[0]
        vec.append(RNG.standard_normal(len(d)) @ d if len(d) else np.zeros(64))
    return len(vec), int(np.linalg.matrix_rank(np.array(vec), 1e-7)) if vec else 0


def main(phases, gam, cls, index, K, KM, out, nsets="6", top="99", anyorder=""):
    d, fl, act = load(phases)
    st, t0 = pf.Study(act, pv.Labels(act)), time.time()
    g = [x for x in pickle.load(open(gam, "rb"))["gammas"] if x["class"] == cls][int(index)]
    S, X, T, K, KM = g["S"], g["X"], Terms(d, fl), int(K), int(KM)
    M = Mass(st, g["y"])
    eq = T.equations(S, X, K)
    sup = {x: minimal(eq[x]) for x in X}
    q, tr, k = reduced(d, S)
    O, A = Orders(T, M, S, KM), AllOrders(st, S, T.tensor, float(top))
    n = len(S)
    if anyorder:                                               # masses by charges at any order: a lower bound of the excess
        O.fail = lambda s: M.fail([S[i] for i in s])
    print("gamma", index, "light", g["light"], "vevs", n, "equations", len(X), "| masses with all vevs on, up to", KM, O.table(range(n)), f"{time.time() - t0:.0f} s {al.memory():.0f} MB", flush=True)
    if O.fail(range(n)):
        print("  not all masses up to this order")
        return
    cuts, rc, forbid, good, steps, clock = [], [], [], [], 0, [0, 0, 0]
    ex = None
    while len(good) < int(nsets) and time.time() - t0 < 5000:
        steps += 1
        if steps % 10 == 0 and steps > 10:
            print(f"   step {steps} lower bound of the excess {ex} cuts {len(cuts)} terms added {len(A.log)} seconds: program {clock[0]:.0f} masses {clock[1]:.0f} terms {clock[2]:.0f}", flush=True)
        t1 = time.time()
        r = solve(q, tr, sup, 0, cuts, rc, forbid=forbid, limit=200, dflat=anyorder != "nod")
        if r is None or r[0] == "time":
            print("  integer program:", "no further set" if r is None else r, flush=True)
            break
        ex, on, ac, status, bound = r
        clock[0] += time.time() - t1
        if ex > 0:
            print("  least excess is positive:", ex, "bound", bound, "vevs", len(on), [S[i] for i in on], "| terms found beyond the table (X, degree, vevs):", sorted(((x, *v) for (x, _), v in A.log.items()), key=lambda v: v[:2]), flush=True)
            break
        rk = lambda s: np.linalg.matrix_rank(q[s], 1e-8) < k  # noqa: E731
        if rk(on):
            m = extend(rk, on, range(n))
            rc.append([i for i in range(n) if i not in m])
            continue
        t1 = time.time()
        why = O.fail(on)
        if why:
            for _ in range(3):
                m = extend(lambda s: bool(O.fail(s)), on, RNG.permutation(n).tolist())
                c = [i for i in range(n) if i not in m]
                if c not in cuts:
                    cuts.append(c)
            clock[1] += time.time() - t1
            continue
        clock[1] += time.time() - t1
        t1 = time.time()
        new = [(x, s) for x in X if x not in ac and (s := A.support(x, on))]
        clock[2] += time.time() - t1
        if new:
            for x, s in new:
                sup[x] = [z for z in sup[x] if not set(s) <= set(z)] + [tuple(s)]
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
