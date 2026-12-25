# ruff: noqa: B023, E501, E741
r"""One clean gamma of one content: hidden-group check, then the complete tree of z4r_e16b_all.py with three changes (task z4r-scan).

  limit   allowed excess (equations - directions). "auto" = t2, the number of hidden roots of phase 2 under gamma that join a vev to an equation: each can
          give one linear identity between the F equations. Roots of phase 0 would remove directions; they are not subtracted (favours "yes").
  real    1: finite level. Masses and Yukawas with at most KM vevs and every rule; strong F condition with the real terms of the table (at most K vevs).
          Equations stay active through real terms of up to TOP vevs. 0: optimistic level of z4r_e16b_all.py (rational polytopes).
  order   the order of the vevs in the tree is recomputed every round from the supports and from the lists of needed vevs.
Writes OUT.json (result, counts, hidden data) and OUT.pkl (survivors).
Run: python FILE PHASES.pkl GAMMAS.pkl INDEX K KM TOP ENUM.exe OUT SECONDS LIMIT REAL
"""

import json
import pickle
import subprocess
import sys
import time

import a2cubed_lattices as al
import numpy as np
import plane_exchange_flat as pf
import plane_exchange_vacuum as pv
from z4r_e16b_all import Hull, flat_cut, strong_all
from z4r_e16b_count import RNG, Mass, Terms, extend, guard, minimal, reduced
from z4r_e16b_gamma import load
from z4r_e16b_sets import AllOrders, Orders, strong


def peak():
    """Peak working set of this process in MB."""
    import ctypes
    from ctypes import wintypes as wt

    class Info(ctypes.Structure):
        _fields_ = [("cb", wt.DWORD), ("faults", wt.DWORD)] + [(x, ctypes.c_size_t) for x in ("peak", "now", "a", "b", "c", "d", "e", "f")]

    i = Info()
    i.cb = ctypes.sizeof(i)
    k, ps = ctypes.windll.kernel32, ctypes.windll.psapi
    k.GetCurrentProcess.restype = wt.HANDLE
    ps.GetProcessMemoryInfo.argtypes = [wt.HANDLE, ctypes.POINTER(Info), wt.DWORD]
    ps.GetProcessMemoryInfo(k.GetCurrentProcess(), ctypes.byref(i), i.cb)
    return i.peak / 2**20


class Small(Terms):
    """Terms with the memory under control: joins in blocks of at most BLOCK rows, at most ROWS rows kept per (target, degree), a memory check after every target."""

    BLOCK, ROWS = 120000, 600000

    def run(self, S, targets, K, cap=None):
        import itertools

        lab = self.lab[S]
        half = {0: (np.zeros((1, 0), np.int8), np.zeros((1, lab.shape[1]), np.int64))}
        for k in range(1, (K + 1) // 2 + 1):
            c = np.fromiter(itertools.chain.from_iterable(itertools.combinations_with_replacement(range(len(S)), k)), np.int8).reshape(-1, k)
            tot = np.zeros((len(c), lab.shape[1]), np.int32)
            for col in range(k):
                tot += lab[c[:, col]].astype(np.int32)
            half[k] = c, tot
            guard()
        out = {t: {} for t in targets}
        for k in range(0, K + 1):
            a, b = k // 2, k - k // 2
            (ca, la), (cb, lb) = half[a], half[b]
            hb = self.hash(lb.astype(np.int64))
            o = np.argsort(hb, kind="stable")
            hb = hb[o]
            for t, v in targets.items():
                ha = self.hash(v[None] - la.astype(np.int64))
                lo, hi = np.searchsorted(hb, ha), np.searchsorted(hb, ha, "right")
                m = hi - lo
                if not m.any():
                    continue
                if m.sum() > 40 * self.ROWS:
                    raise MemoryError("too many joins")
                rows, got, start, cum = np.flatnonzero(m), [], 0, np.cumsum(m[m > 0])
                while start < len(rows):
                    end = max(start + 1, int(np.searchsorted(cum, (cum[start - 1] if start else 0) + self.BLOCK, "right")))
                    r = rows[start:end]
                    i = np.repeat(r, m[r])
                    j = o[np.concatenate([np.arange(lo[x], hi[x]) for x in r])]
                    z = np.hstack([ca[i], cb[j]])
                    if a:
                        z = z[z[:, a - 1] <= z[:, a]]
                    if len(z):
                        got.append(np.unique(np.sort(z, 1), axis=0))
                    start = end
                    if sum(map(len, got)) > 2 * self.ROWS:
                        got = [np.unique(np.vstack(got), axis=0)]
                        if len(got[0]) > self.ROWS:
                            raise MemoryError("too many terms")
                    guard()
                if got:
                    out[t][k] = np.unique(np.vstack(got), axis=0) if len(got) > 1 else got[0]
                guard()
        return out

    def equations(self, S, X, K):
        out = {}
        for x in X:
            out.update(Terms.equations(self, S, [x], K))
            guard()
        return out


class SmallOrders(Orders):
    """Orders with the targets taken two at a time."""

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
        by = {}
        for e in ents:
            by.setdefault(key[e], []).append(e)
        names = sorted(tar)
        for lo in range(0, len(names), 2):
            r = T.run(S, {k: tar[k] for k in names[lo: lo + 2]}, KM)
            for name, v in r.items():
                for e in by[name]:
                    best = self.sup[e]
                    for k, z in sorted(v.items()):
                        if k + len(e) < 3:
                            continue
                        for m in z.tolist():
                            b = sum(1 << i for i in set(m))
                            if any(c & ~b == 0 for c, _ in best):
                                continue
                            ids = [*e, *(S[p] for p in m)]
                            if (sum(eta[i] for i in ids) - T.d["etaW"]) % 1 == 0 and T.fl.allowed(ids):
                                best.append((b, k))
            del r
            guard()


class Table(Hull):
    """Span of the exponent differences of the real terms with at most `top` vevs."""

    def __init__(self, eq, S, top):
        self.eq, self.S, self.top = eq, S, top

    def span(self, x, on):
        son = set(on)
        ms = [m for k, z in self.eq[x].items() if k <= self.top for m in z if set(m) <= son]
        if len(ms) < 2:
            return np.zeros((0, len(self.S)))
        e = np.array([np.bincount(m, minlength=len(self.S)) for m in ms], float)
        e = e[1:] - e[0]
        u, s, vh = np.linalg.svd(e, full_matrices=False)
        return vh[s > 1e-8]


def hidden(d, G, g):
    """Phases of the hidden roots, roots of phase 2 from a vev to an equation, multiplets with two components among vevs and equations."""
    n, root = len(d["q"]), list(range(len(d["q"])))

    def find(i):
        while root[i] != i:
            i = root[i]
        return i

    for j in G["joins"]:
        for a, b in j:
            root[find(a)] = find(b)
    y, S, X = g["y"], set(g["S"]), set(g["X"])
    swapped = {i for i, j in enumerate(d["img"]) if i != j}
    ph = [sorted({int(y[b] - y[a]) % 4 for a, b in j if a not in swapped and b not in swapped}) for j in G["joins"]]
    t2 = sum(any((a in S and b in X) for a, b in j) for j in G["joins"])
    t0 = sum(any((a in S and y[b] == 0) for a, b in j) for j in G["joins"])
    mult = {}
    for i in range(n):
        mult.setdefault(find(i), []).append(i)
    ties = [[(i, "S" if i in S else "X") for i in v if i in S | X] for v in mult.values() if len(set(v) & (S | X)) > 1]
    return {"hidden roots": len(G["hidden"]), "root phases": ph, "t2": t2, "t0": t0, "tied multiplets": ties}


def main(phases, gam, index, K, KM, top, exe, out, seconds, limit, real):
    d, fl, act = load(phases)
    st, t0 = pf.Study(act, pv.Labels(act)), time.time()
    G = pickle.load(open(gam, "rb"))
    g = [x for x in G["gammas"] if x["class"] == "clean"][int(index)]
    S, X, T, K, KM, real = g["S"], g["X"], Small(d, fl), int(K), int(KM), int(real)
    hid = hidden(d, G, g)
    limit = hid["t2"] if limit == "auto" else int(limit)
    rec = {"index": int(index), "vevs": len(S), "equations": len(X), "number of gammas": g["number"], "light": str(g["light"]), "allowed": list(g["allowed"]),
           "hidden": hid, "limit": limit, "K": K, "KM": KM, "top": float(top), "real": real}
    print("gamma", index, rec, flush=True)

    def done(res, **kw):
        rec.update(result=res, seconds=round(time.time() - t0), MB=round(al.memory()), peak_MB=round(peak()), **kw)
        json.dump(rec, open(out + ".json", "w"), default=int)
        print("  RESULT", res, {k: v for k, v in kw.items() if k != "survivors"}, flush=True)

    def work():
        M, n = Mass(st, g["y"]), len(S)
        if n > 62 or len(X) > 63:
            return done("too large for the tree")
        why = M.fail(S)
        if why:
            return done("no masses", fails=why)
        if float(seconds) <= 0:
            return done("probe")
        eq = T.equations(S, X, K)
        sup = {x: minimal(eq[x]) for x in X}
        q, _, k = reduced(d, S)
        Q, tr = d["q"][S], d["q"].sum(0)
        A = AllOrders(st, S, T.tensor, float(top))
        O = SmallOrders(T, M, S, KM) if KM else None
        fail = (lambda s: bool(O.fail(s))) if KM else (lambda s: M.fail([S[i] for i in s]) is not None)
        rec["charge rank"] = int(k)
        rec["equations with a term up to K"] = sum(bool(v) for v in eq.values())
        if KM and fail(range(n)):
            return done("no masses up to KM", fails=O.fail(range(n)))
        p = subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
        hits, imp, good, rounds, stat = set(), set(), [], 0, {"flat": 0, "rank": 0, "mass": 0, "term": 0, "strong": 0}
        res, kinds, H, nodes = "time", {}, Table(eq, S, K) if real else Hull(st, S, float(top)), 0
        while time.time() - t0 < float(seconds):
            rounds += 1
            w = np.zeros(n)                                        # vevs in most supports and needed lists first
            for v in sup.values():
                for s in v:
                    w[list(s)] += 1 / len(s) ** 2
            for h in hits:
                w[list(h)] += 1 / len(h) ** 2
            pos = np.argsort(np.argsort(-w, kind="stable"), kind="stable")
            put = lambda s: sum(1 << int(pos[i]) for i in s)  # noqa: E731
            back = np.argsort(pos)
            lines = [f"{n} {limit - k} 60 {len(X)}", *(" ".join(["0", *(str(put(s)) for s in sup[x])]) for x in X), " ".join(["0", *(str(put(s)) for s in hits)]),
                     " ".join(["0", *(f"{put(i)} {put(h)}" for i, h in imp)])]
            p.stdin.write("\n".join(lines) + "\n")
            p.stdin.flush()
            sols = []
            while not (z := p.stdout.readline()).startswith("end"):
                assert z, "enumerator stopped"
                sols.append(sorted(int(back[j]) for j in range(n) if int(z) >> j & 1))
            nodes = int(z.split()[1])
            if not rounds % 20 or not sols:
                print(f"   round {rounds} solutions {len(sols)} tree nodes {nodes} cuts {stat} lists {len(hits)} implications {len(imp)} {time.time() - t0:.0f} s {al.memory():.0f} MB", flush=True)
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
                if len(ac) + len(new) - len(on) + k > limit:
                    continue
                act_ = [*ac, *(x for x, _ in new)]
                J = strong_all(H, act_, on)
                if J:
                    stat["strong"] += 1
                    son2, T_ = set(on), set()
                    for x in J:
                        T_ |= set(min((z for z in sup[x] if set(z) <= son), key=lambda z: len(set(z) - T_)))
                    for i in RNG.permutation(n).tolist():
                        if i not in son2 and H.dim(J, sorted(son2 | {i})) < len(J):
                            son2.add(i)
                    imp.add((tuple(sorted(T_)), tuple(i for i in range(n) if i not in son2)))
                    kinds[len(J)] = kinds.get(len(J), 0) + 1
                    continue
                na, rank = strong(eq, on)
                good.append({"on": [S[i] for i in on], "active": act_, "excess": len(act_) - len(on) + int(k), "equations with a term up to K": na, "strong rank, real terms up to K": rank,
                             "orders": {u: v[2] for u, v in O.table(on).items()} if KM else None})
                res = "found"
            if res == "found":
                break
            guard()
        p.stdin.close()
        good.sort(key=lambda r: (r["excess"], len(r["on"])))
        pickle.dump({"S": S, "X": X, "y": g["y"], "light": g["light"], "eq": eq, "good": good, "result": res, "sup": sup, "hits": hits, "imp": imp, "terms": A.log}, open(out + ".pkl", "wb"))
        done(res, rounds=rounds, cuts=stat, lists=len(hits), implications=len(imp), nodes=nodes, strong_groups=kinds, largest_term=max((v[0] for v in A.log.values()), default=0), survivors=good[:6],
             n_survivors=len(good))


    try:
        return work()
    except MemoryError as err:
        return done("memory", where=str(err)[:80])


if __name__ == "__main__":
    main(*sys.argv[1:])
