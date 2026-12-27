"""Lowest order of the mu term of the top's H_u, over all vev sets of 28:684, without covectors.

Every product h L_l v_1 ... v_k with k <= K that is neutral under the 16 charges gives a cut: the
classes in it are not all on. The integer program with D = 0, tie of the halves, top and masses
(det192_28_684_cone.py) is then solved with those cuts. If it is impossible: every vev set with
masses and top allows by charge a mu term with K vevs or fewer. If a set is found, its cone is
tested: any H_u L term of higher order is added as a new cut and the program goes on; a set without
any is protected at every order (each L with its own covector, by Farkas).
With capN instead of K: only actual products count (whole powers, charges and sectors, <= N vevs).
Run: ... python FILE {su5|sm} H {K|capN} TYPES SECONDS MAXITER [mix] [vmaxN]
"""

import json
import sys
import time

import det192_28_684_cone as cone
import det192_28_684_cov as cov
import det192_28_684_lib as lib
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

MASK = np.random.default_rng(3).integers(-2**60, 2**60, 16)


def multisets(h, k):
    n = len(h)
    idx, s = np.arange(n, dtype=np.int16)[:, None], h.copy()
    for _ in range(k - 1):
        rep = n - idx[:, -1].astype(int)
        base = np.repeat(np.arange(len(idx)), rep)
        off = np.arange(len(base)) - np.repeat(np.cumsum(rep) - rep, rep)
        new = (idx[base, -1] + off).astype(np.int16)
        idx, s = np.column_stack([idx[base], new]), s[base] + h[new]
    return s, idx


def supports(q, targets, top):
    """Minimal supports of the multisets of at most `top` rows of q with sum in targets (exact)."""
    with np.errstate(over="ignore"):
        h = q @ MASK
        lev = {}
        for k in range(1, (top + 1) // 2 + 1):
            s, i = multisets(h, k)
            o = np.argsort(s, kind="stable")
            lev[k] = s[o], i[o]
        out = set()
        for t in targets:
            g = t @ MASK
            for k in range(1, top + 1):
                a, b = k // 2, k - k // 2
                sb, ib = lev[b]
                sa, ia = lev[a] if a else (np.zeros(1, np.int64), np.zeros((1, 0), np.int16))
                lo = np.searchsorted(sb, g - sa)
                c = np.searchsorted(sb, g - sa, "right") - lo
                w = np.repeat(np.arange(len(sa)), c)
                off = np.arange(len(w)) - np.repeat(np.cumsum(c) - c, c)
                rows = np.hstack([ia[w], ib[lo[w] + off]])
                for r in np.unique(np.sort(rows, 1), axis=0) if len(rows) else ():
                    assert (q[r].sum(0) == t).all()
                    out.add(frozenset(r.tolist()))
    keep = []
    for x in sorted(out, key=len):
        if not any(z <= x for z in keep):
            keep.append(x)
    return keep


def cone_support(S, t, cost=None):
    r = linprog(np.ones(len(S)) if cost is None else cost, A_eq=S.T, b_eq=t,
                bounds=(0, None), method="highs-ds")
    return None if r.status else (set(np.flatnonzero(r.x > 1e-9).tolist()), float(r.x.sum()))


def integer_term(q, k, on, t, cap):
    """Shortest product of at most `cap` vevs of the classes `on` with charge t and sum of sectors
    kt = t[-1] mod 6, by an integer program; None if there is none."""
    n = len(on)
    a = np.vstack([np.hstack([q[on].T, np.zeros((q.shape[1], 1))]), np.r_[k[on], -6]])
    r = milp(np.r_[np.ones(n), 0], integrality=np.ones(n + 1), bounds=Bounds(0, cap),
             constraints=[LinearConstraint(a, t, t),
                          LinearConstraint(np.r_[np.ones(n), 0], 0, cap)])
    if r.x is None:
        assert r.status == 2, r.message
        return None
    z = np.round(r.x).astype(int)
    assert (a @ z == t).all()
    return {on[i] for i in np.flatnonzero(z[:n])}, int(z[:n].sum())


def exact_loop(mode, h, types, sec, itmax, cap, mix=False, vmax=None):
    """As main, but a cut needs an actual product: whole powers, charges and sectors. A set that is
    left has no H_u L term with `cap` vevs or fewer, discrete symmetries included."""
    f, _, _ = lib.load()
    p, t0 = lib.Pieces(f), time.time()
    s = cov.vevs(p, mode)
    q = np.array([np.round(x * p.den) for x, _ in s]).astype(np.int64)
    km = {int(m): int(f.k[np.flatnonzero(f.mult == m)[0]]) for m in range(f.mult.max() + 1)}
    kk = [{sum(km[-i] for i in m)} if min(m) < 0 else {int(p.k[i]) for i in m} for _, m in s]
    assert all(len(x) == 1 for x in kk)
    k = np.array([x.pop() for x in kk])
    ell = sorted({(*p.iq[i], p.k[i]) for i in p.of("L")})
    goal = [np.r_[-(p.iq[h] + np.array(w[:-1])), -(p.k[h] + w[-1])] for w in ell]
    if mix:
        return mixed(p, s, q, k, mode, h, types, sec, itmax, cap, vmax)
    cuts, rng = [], np.random.default_rng(0)

    def absorb(z):
        nonlocal cuts
        if not any(c <= z for c in cuts):
            cuts = [c for c in cuts if not z <= c] + [z]
    for it in range(itmax):
        r, on, _ = cone.build(p, h, mode == "su5", types, mu=False, seconds=sec, cuts=cuts,
                              vmax=vmax)
        if on is None:
            print(mode, h, "vmax", vmax, "cap", cap, it, r.status, r.message.split(".")[0],
                  "cuts", len(cuts), f"{time.time() - t0:.0f} s", flush=True)
            return
        new = [z for t in goal if (z := integer_term(q, k, on, t, cap))]
        if not new:
            print(mode, h, "NO TERM up to", cap, len(on), json.dumps([s[i][1] for i in on]),
                  f"{time.time() - t0:.0f} s", flush=True)
            with open(lib.WORK / f"mu_{mode}_{h}.jsonl", "a") as fo:
                fo.write(json.dumps({"cap": cap, "pieces": [s[i][1] for i in on]}) + "\n")
            return
        for z, _ in new:
            absorb(z)
        for t in goal:                                # other products, from random subsets
            for _ in range(4):
                sub = [i for i in on if rng.random() < .7]
                z = integer_term(q, k, sub, t, cap) if sub else None
                if z:
                    absorb(z[0])
        print("  ", it, "set of", len(on), "mu with vevs:", min(n for _, n in new), "cuts",
              len(cuts), f"{time.time() - t0:.0f} s", flush=True)


def mixed(p, s, q, k, mode, h, types, sec, itmax, cap, vmax):
    """The light H_u may be any mixture that contains h: the 13 x 16 matrix has a zero block of rows
    A (h among them) and columns B with |A| + |B| >= 17. Cuts carry the row and column classes."""
    t0, cuts, rng = time.time(), {}, np.random.default_rng(0)
    hs, ls = p.of("Lc").tolist(), p.of("L").tolist()

    def absorb(t, z):
        old = cuts.setdefault(t, [])
        if not any(c <= z for c in old):
            cuts[t] = [c for c in old if not z <= c] + [z]
    # to start with, all products of at most five vevs made of three classes or fewer
    for t in {tuple([*(-p.iq[a] - p.iq[b]), -(p.k[a] + p.k[b])]) for a in hs for b in ls}:
        for z in supports(q, [np.array(t[:-1])], 5):
            if len(z) < 4 and (g := integer_term(q, k, sorted(z), np.array(t), 5)):
                absorb(t, g[0])
    print(mode, h, "first cuts", sum(map(len, cuts.values())), f"{time.time() - t0:.0f} s",
          flush=True)
    for it in range(itmax):
        r, on, _ = cone.build(p, h, mode == "su5", types, mu=False, seconds=sec, cuts=cuts,
                              mixed=True, vmax=vmax)
        n = sum(map(len, cuts.values()))
        if on is None:
            print(mode, h, "mixtures, vmax", vmax, "cap", cap, it, r.status,
                  r.message.split(".")[0], "cuts", n, f"{time.time() - t0:.0f} s", flush=True)
            (lib.WORK / f"cuts_{mode}_{h}.json").write_text(json.dumps([
                [list(map(int, t)), [sorted(map(int, c)) for c in cs]] for t, cs in cuts.items()]))
            return
        rows = [a for a, z in zip(hs, r.x[r.at:r.at + 13], strict=True) if z < .5]
        cols = [b for b, z in zip(ls, r.x[r.at + 13:r.at + 29], strict=True) if z < .5]
        goal = {tuple([*(-p.iq[a] - p.iq[b]), -(p.k[a] + p.k[b])]) for a in rows for b in cols}
        low = []
        for t in goal:
            for j in range(4):
                sub = [i for i in on if j == 0 or rng.random() < .7]
                z = integer_term(q, k, sub, np.array(t), cap) if sub else None
                if z:
                    absorb(t, z[0])
                    low.append(z[1])
                elif not j:
                    break
        if not low:
            print(mode, h, "BLOCK FOUND up to", cap, "rows", rows, "columns", cols, len(on),
                  json.dumps([s[i][1] for i in on]), f"{time.time() - t0:.0f} s", flush=True)
            with open(lib.WORK / f"mix_{mode}_{h}.jsonl", "a") as fo:
                fo.write(json.dumps({"cap": cap, "rows": rows, "columns": cols,
                                     "pieces": [s[i][1] for i in on]}) + "\n")
            return
        print("  ", it, "set of", len(on), "block", len(rows), "x", len(cols), "terms with vevs",
              min(low), "cuts", n, f"{time.time() - t0:.0f} s", flush=True)


def main(mode, h, top, types, sec, itmax):
    f, _, _ = lib.load()
    p, t0 = lib.Pieces(f), time.time()
    s = cov.vevs(p, mode)
    q = np.array([np.round(x * p.den) for x, _ in s]).astype(np.int64)
    ell = np.unique(p.iq[p.of("L")], axis=0)
    cuts = supports(q, [-(p.iq[h] + w) for w in ell], top)
    print(mode, h, "K", top, "cuts", len(cuts), "sizes", np.bincount([len(c) for c in cuts]),
          f"{time.time() - t0:.0f} s", flush=True)
    C = q / p.den
    for it in range(itmax):
        r, on, _ = cone.build(p, h, mode == "su5", types, mu=False, seconds=sec, cuts=cuts)
        if on is None:
            print("  ", it, r.status, r.message.split(".")[0], f"cuts {len(cuts)}",
                  f"{time.time() - t0:.0f} s", flush=True)
            return
        new = [z for w in ell if (z := cone_support(C[on], -(p.iq[h] + w) / p.den))]
        if not new:
            print("   PROTECTED", len(on), json.dumps([s[i][1] for i in on]),
                  f"{time.time() - t0:.0f} s", flush=True)
            with open(lib.WORK / f"mu_{mode}_{h}.jsonl", "a") as fo:
                fo.write(json.dumps({"pieces": [s[i][1] for i in on]}) + "\n")
            return
        rng = np.random.default_rng(it)
        for w in ell:                                 # other supports of the same terms
            new += [z for _ in range(6) if (z := cone_support(
                C[on], -(p.iq[h] + w) / p.den, rng.uniform(.05, 1, len(on)) ** 2))]
        n0 = min(n for _, n in new)
        for z, _ in new:
            z = {on[i] for i in z}
            if not any(set(c) <= z for c in cuts):
                cuts = [c for c in cuts if not z <= set(c)] + [z]
        print("  ", it, "set of", len(on), "mu at (real) order", round(n0, 1), "cuts", len(cuts),
              f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    a = sys.argv
    if a[3].startswith("cap"):
        exact_loop(a[1], int(a[2]), a[4].split(","), float(a[5]), int(a[6]), int(a[3][3:]),
                   "mix" in a, next((int(t[4:]) for t in a if t.startswith("vmax")), None))
    else:
        main(a[1], int(a[2]), int(a[3]), a[4].split(","), float(a[5]), int(a[6]))
