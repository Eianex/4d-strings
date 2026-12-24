# ruff: noqa: E501, E741
"""Exhaustive search: every extra pair massive AND rank-3 Yukawas with the protected bidoublet (task light-vector, added after the start).
Run: python MODEL WIDE.json SECONDS KMAX CHI N|no DUMMY YUKAWA(q,l,ql,no) [OUT.json]

Terms of at most KMAX vevs. Light fields are null vectors of the mass matrices, so "all pairs massive and rank 3" is one statement on block matrices:
  quarks  rows q^c,          columns anti-q^c and Q                      must have full row rank;
  leptons rows L and anti-l^c, columns H_u-type and l^c                   must have full row rank;
  d       rows anti-d,        columns d and DUMMY extra columns: pairs left to v_R, by a term anti-d q^c N v^k (N given) or by assumption (N = no).
Generic rank = largest matching, an upper bound for any coefficients. If a matching is short, Hall's theorem gives rows W whose neighbours are too few:
some term from W to a new column must be on. The tree branches over those terms; each branch forbids the terms of its elder sisters, so nothing is visited twice.
A set of vevs is alive if both real covectors exist (H_u and chi' protected at every order; linear program) and it has one component of each multiplet.
An exhausted tree means: no set of vevs works at this order, F = 0 and the Fayet-Iliopoulos term not even used."""

import json
import sys
import time
from collections import Counter

import a2cubed_check_models as cm
import light_vector_lib as lv
import numpy as np
from light_vector_dive import Dive, Repair
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching


class Tree:
    def __init__(self, M, kmax, chi, N, dummy, yuk):
        self.M, self.D = M, Dive(M, kmax)
        D, st = self.D, M.st
        D.w = np.ones(len(D.V))
        self.h = next(st.H[t] for t in st.top)
        self.chi, self.N = chi, N
        hd = M.partner(self.h)
        self.T1 = [D.q[self.h] + D.q[x] for x in M.of(lv.L)]
        self.T2 = [D.q[chi] + D.q[x] for x in M.of(lv.E, M.r(chi))]
        self.ex = [M.partner(chi)] + ([N] if N else [])
        self.graph = {"q": {}, "l": {}, "d": {}, "P": {}}
        self.rows = {k: [] for k in self.graph}
        B = M.blocks()
        ql = "q" in yuk, "l" in yuk
        self.rows["q"] = list(B["q^c"][0]) if ql[0] else list(B["q^c"][1])
        eb = [x for x in B["l^c"][1] if x != chi]
        self.rows["l"] = ([*B["L"][0], *eb]) if ql[1] else [*B["L"][1], *eb]
        self.rows["d"] = list(B["d"][1])
        self.rows["P"] = [x[0] for x in B["Phi"][0] if x[0] != self.h[0]]
        for (nm, i, j), sets in D.mons.items():
            if nm == "q^c":
                self.put("q", *((i, ("m", j)) if ql[0] else (j, i)), sets)
            elif nm == "L":
                self.put("l", *((i, ("m", j)) if ql[1] else (j, ("m", i))), sets)
            elif nm == "l^c" and j != chi:
                self.put("l", j, i, sets)
            elif nm == "d":
                self.put("d", j, i, sets)
            elif nm == "Phi" and self.h[0] not in (i[0], j[0]):
                self.put("P", i[0], j[0], sets)
                self.put("P", j[0], i[0], sets)
        for x in self.rows["d"]:
            for n in range(dummy):
                if N is None:  # assumed, not derived: only for a proof that nothing works
                    self.graph["d"][x, ("v_R", n)] = {frozenset()}
                    continue
                for y in M.of(lv.D, 1):  # anti-d q^c N v^k or anti-d q^c N' v^k: a real mass term proportional to v_R
                    for z in (N, M.partner(chi)):
                        self.put("d", x, ("v_R", n), D.triple((x, y, z)))
        if ql[0]:
            for q in M.of(lv.Q):
                for u in M.of(lv.U):
                    self.put("q", u, q, D.triple((q, u, self.h)))
        if ql[1]:
            for x in M.of(lv.L, 0):
                for e in M.of(lv.E):
                    self.put("l", x, e, D.triple((x, e, hd)))
        self.rng = None
        self.cert, self.stat = np.zeros((0, len(D.V)), bool), Counter()
        # terms dead on their own
        for g in self.graph.values():
            for k in list(g):
                g[k] = {s for s in g[k] if self.alive(s)}
                if not g[k]:
                    del g[k]

    def put(self, g, r, c, sets):
        if sets:
            self.graph[g].setdefault((r, c), set()).update(frozenset(s) for s in sets)

    def alive(self, C):
        D = self.D
        if len({D.mult[i] for i in C}) < len(C):
            return False
        ix = sorted(C)
        if self.cert.shape[0] and self.cert[:, ix].all(1).any():
            return True
        self.stat["LP"] += 1
        y1 = D.cone(self.T1, set(C), self.ex)
        if y1 is None:
            return False
        y2 = D.cone(self.T2, set(C), [])
        if y2 is None:
            return False
        good = (D.a @ y1[: self.M.n] >= -1e-9) & (D.a @ y2[: self.M.n] >= -1e-9)
        self.cert = np.vstack([self.cert[-3000:], good])
        return True

    def hall(self, g, C, live, top=False):
        """None if the matching of the terms inside C is complete, else the terms that could enlarge it."""
        rows = self.rows[g]
        cols = sorted({c for _, c in self.graph[g]}, key=str)
        at, ro = {c: i for i, c in enumerate(cols)}, {r: i for i, r in enumerate(rows)}
        on = [(ro[r], at[c]) for (r, c), ss in self.graph[g].items() if any(s <= C or (top and s in live) for s in ss)]
        A = np.zeros((len(rows), max(len(cols), 1)), int)
        for i, j in on:
            A[i, j] = 1
        m = maximum_bipartite_matching(csr_matrix(A), perm_type="column")
        free = [i for i in range(len(rows)) if m[i] < 0]
        if not free:
            return None
        back = {int(c): i for i, c in enumerate(m) if c >= 0}
        best = None
        for f in free:
            W, N, todo = {f}, set(), [f]
            while todo:
                i = todo.pop()
                for j in np.flatnonzero(A[i]):
                    if j not in N:
                        N.add(int(j))
                        W.add(back[int(j)])
                        todo.append(back[int(j)])
            t = {s for (r, c), ss in self.graph[g].items() if ro[r] in W and at[c] not in N for s in ss if s in live and not s <= C}
            if best is None or len(t) < len(best):
                best = t
        return best

    def run(self, seconds, keep=1, leaf=None):
        t0, self.found, self.stop = time.time(), [], False
        self.deep = Counter()

        def go(C, dead, live, depth):
            if self.stop or time.time() - t0 > seconds:
                self.stop = True
                return
            self.stat["nodes"] += 1
            self.deep[depth] += 1
            live = {s for s in live if s <= C or (not any(z <= C | s for z in dead) and self.alive(C | s))}
            if any(self.hall(g, C, live, True) is not None for g in self.graph):  # not even with every living term on
                self.stat["short"] += 1
                return
            br = [b for b in (self.hall(g, C, live) for g in self.graph) if b is not None]
            if not br:
                S = leaf(C) if leaf else C
                self.stat["complete"] += 1
                if S:
                    self.found.append((C, S))
                    self.stop = len(self.found) >= keep
                return
            br = min(br, key=len)
            kids = sorted(br, key=lambda s: (len(s - C) + (self.rng.random() * 2 if self.rng else 0), sorted(s)))
            dead = list(dead)
            for s in kids:
                if any(z <= C | s for z in dead):
                    continue
                go(C | s, dead, live, depth + 1)
                if self.stop:
                    return
                dead.append(C | s)

        go(frozenset(), [], {s for g in self.graph.values() for ss in g.values() for s in ss}, 0)
        return not self.stop


def closer(T, rng, tries=6):
    """leaf(C): fill the set until D = 0 has an exact point with SU(3) x SU(2) x SU(2)_R x U(1)_X left; N is any partner of an l^c the covector allows."""
    M, D, memo = T.M, T.D, {}
    st = M.st
    lu = {st.u[b] for b in np.flatnonzero(abs(st.Y[st.H.index(T.h)]).max(0) > 0)}

    def leaf(C):
        T.stat["leaf"] += 1
        for N in [T.N] if T.N else [M.partner(e) for e in M.of(lv.E, 1)]:
            if D.cone(T.T1, set(C), [M.partner(T.chi), N]) is None:
                continue
            if N not in memo:
                memo[N] = Repair(D, T.h, T.chi, N, rng, lu)
                memo[N].no = []
            S = memo[N].close([(0, 0, 0, 0, C)], tries)
            st.set_vevs(D.V)
            if S:
                return {"H": T.h, "chi": T.chi, "N": N, "S": S}
        return None

    return leaf


def main(name, wide, seconds, kmax, chi, N, dummy, yuk, out="", keep="1", seed="0"):
    M = lv.LR(lv.load(name, wide))
    eb, e = M.of(lv.EB, 1), M.of(lv.E, 1)
    chi = tuple(map(int, chi.split(".")))
    assert chi in eb
    Ns = {"no": [None], "all": [M.partner(x) for x in e]}.get(N) or [M.partner(next(x for x in e if x[0] == int(N)))]
    for n in Ns:
        T = Tree(M, int(kmax), chi, n, int(dummy), yuk)
        t0 = time.time()
        rng = np.random.default_rng(int(seed))
        T.rng = rng if int(seed) else None
        done = T.run(float(seconds), int(keep), closer(T, rng) if out else None)
        print(name, "chi'", chi, "N", n, "k <=", kmax, "d pairs left to v_R", dummy, "Yukawas", yuk, "| terms", sum(len(s) for g in T.graph.values() for s in g.values()),
              "| EXHAUSTED" if done else "| time over or found", dict(T.stat), "depth", max(T.deep), "found", len(T.found), round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
        if T.found:
            print("  vevs", [T.D.V[i] for i in sorted(T.found[0][0])], flush=True)
            if out:
                with open(out, "w", encoding="utf8") as fo:
                    json.dump([x for _, x in T.found], fo)


if __name__ == "__main__":
    lv.guard()
    main(*sys.argv[1:])
