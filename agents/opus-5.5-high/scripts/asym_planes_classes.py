# ruff: noqa: E501, E741
r"""Does the half turn, times a gauge element of order N, protect one Higgs pair with all masses and mixings allowed?  (task asym-planes, part 4)

Classes modulo N (N even, W has class t = N/2).  Superfields: plane state r: t + r.delta; point state p fixed by s: t + p.delta + (0, 0, N/2) for the three copies; an exchanged pair p, s p: t + p.delta + three times 0 and three times N/2.
The relative signs of all the fixed p are equal: p - p' lies in the fixed lattice F, where the lift of the half turn is trivial.
For a species X with mirror partners X~: a mass X X~ is allowed when the classes add up to t.  net_X(c) = number of X of class c minus number of X~ of class t - c.
Wanted: net_Q = 3 at q, net_u = 3 at t - q - hu, net_d = 3 at t - q - hd, doublets = 3 at l, 1 at hd, -1 at t - hu, net_e = 3 at t - l - hd, and hu + hd != t.
delta runs over ALL homomorphisms of the lattice of charges to Z_N (exact propagation, no draws).
Run: python FILE SCAN.json N
"""
import json
import sys
from collections import Counter

import numpy as np
from asym_planes_lattice import NIEMEIER, states
from asym_planes_scan import basis, colour
from asym_planes_turn import half_turn, species


class Affine:
    """Solutions chi in Z_N^f of linear equations n.chi = c (N a power of a prime)."""

    def __init__(self, N, f, p=None, G=None):
        self.N, self.p, self.G = N, np.zeros(f, int) if p is None else p, np.eye(f, dtype=int) if G is None else G

    def impose(self, n, c):
        N = self.N
        d = int(c - n @ self.p) % N
        v = self.G @ n % N
        if not v.any():
            return self if d == 0 else None
        g = np.gcd(v, N)
        i = int(np.where(v == 0, N + 1, g).argmin())
        gi = int(g[i])
        if d % gi:
            return None
        u = pow(int(v[i]) // gi, -1, N)                                # v_i u = gi (mod N)
        h = self.G[i] * u % N
        p = (self.p + d // gi * h) % N
        G = (self.G - np.outer(v // gi, h)) % N
        G[i] = N // gi * h % N
        return Affine(N, 0, p, G[G.any(1)])

    def value(self, n):
        """The value of n if it is fixed, else None."""
        return int(n @ self.p) % self.N if not (self.G @ n % self.N).any() else None

    def size(self):
        return len(self.G)


def table(case, s, z, full=False):
    """{species: [(row of integers, spread)]}: spread = classes of the copies relative to t + p.delta in units of N/2."""
    name = case.split()[0]
    i2 = {"a": 1, "b": 4, "c": 4}[case[-1]] if case.startswith("A5") else {"A7^2D5^2 a": 2, "A7^2D5^2 b": 3, "A7^2D5^2 c": 1, "A9^2D6": 2, "A11D7E6": 1, "A15D9": 1}[case]
    x = [np.array(v) for v in s["x"]]
    w = np.array(z["w"])
    M = half_turn(case, x, w)
    r, k, T = states(name, i2, x)
    c, w2 = colour(name)
    U = r[k == 1]
    B = basis(np.vstack([(U + U @ M.T) / 2, (T + T @ M.T) / 2]))
    D = np.linalg.pinv(B)
    rows, vec = {}, {}
    for P, spread in ((U, (0, 0, 0)), (T, (0, 0, 1))):
        sp = species(P, c, w2, w)
        q = P @ M.T
        fx = np.abs(q - P).max(1) < 1e-6
        done = set()
        for i, a in enumerate(sp):
            key = tuple(np.round(P[i], 3) + 0.)
            if a is None or key in done:
                continue
            done.add(tuple(np.round(q[i], 3) + 0.))
            n = (P[i] + q[i]) / 2 @ D
            assert np.abs(n - np.round(n)).max() < 1e-4
            rows.setdefault(a, []).append((np.round(n).astype(int), spread if fx[i] else (0, 0, 0, 1, 1, 1), P is U))
            vec.setdefault(a, []).append([-P[i]] if fx[i] else [-P[i], -q[i]])
    if full:
        return rows, len(B), vec, -3 * (U.sum(0) + T.sum(0))
    return rows, len(B)


Z4R = [(1,), (0,), (0,), (1,)]                                      # order 4: matter 1, Higgs 0, W 2; the other solutions are this one times hypercharge, the weak centre and its own square (R9402)


def assign(sys_, todo, need, N):
    """Give every state of a species a class so that the net numbers reach `need`: depth first over the free values."""
    t = N // 2
    if not todo:
        if not any(need.values()):
            yield sys_
        return
    if sum(abs(v) for v in need.values()) > sum(len(i[0][1]) for i in todo):
        return
    # the state with the fewest free values first
    j = next((j for j, i in enumerate(todo) if sys_.value(i[0][0]) is not None), 0)
    (n, spread, _), sg = todo[j]
    v = sys_.value(n)
    for a in ([v] if v is not None else range(N)):
        s2 = sys_.impose(n, a)
        if s2 is None:
            continue
        nd = Counter(need)
        for e in spread:
            cl = (t + a + e * t) % N
            nd[cl if sg > 0 else (t - cl) % N] -= sg
        yield from assign(s2, todo[:j] + todo[j + 1:], nd, N)


def items(rows, x):
    return [(i, 1) for i in rows.get(x, [])] + [(i, -1) for i in rows.get("~" + x, [])]


def search_colour(rows, f, N, only=None):
    """Every solution for the coloured states and the doublets: (q, hu, hd, l, Affine)."""
    t = N // 2
    dub = [(i, 1) for i in rows.get("L or H_d", [])] + [(i, -1) for i in rows.get("H_u", [])]
    R = only or [range(N)] * 4                                         # q, hu, hd, l
    for q in R[0]:
        for s1 in assign(Affine(N, f), items(rows, "Q"), Counter({q: 3}), N):
            for hu in R[1]:
                for hd in R[2]:
                    if (hu + hd - t) % N == 0:
                        continue
                    for s2 in assign(s1, items(rows, "u"), Counter({(t - q - hu) % N: 3}), N):
                        for s3 in assign(s2, items(rows, "d"), Counter({(t - q - hd) % N: 3}), N):
                            for l in R[3]:
                                if (l + hu - t) % N == 0:              # L H_u must not be allowed either
                                    continue
                                need = Counter({l: 3})
                                need[hd] += 1
                                need[(t - hu) % N] -= 1
                                for s4 in assign(s3, dub, need, N):
                                    yield q, hu, hd, l, s4


def search(rows, f, N, limit=50, only=None):
    """Class patterns with the charged singlets included (one solution for each solution of the rest)."""
    t, out = N // 2, []
    for q, hu, hd, l, s4 in search_colour(rows, f, N, only):
        s5 = next(assign(s4, items(rows, "e"), Counter({(t - l - hd) % N: 3}), N), None)
        if s5 is not None:
            out.append((q, hu, hd, l, s5))
            if len(out) >= limit:
                break
    return out


if __name__ == "__main__":
    d = json.loads(open(sys.argv[1]).read())
    N = int(sys.argv[2])
    for case, kinds in d.items():
        for j, s in enumerate(kinds):
            for z in s["sol"]:
                if z["miss"] or half_turn(case, [np.array(v) for v in s["x"]], np.array(z["w"])) is None:
                    continue
                rows, f = table(case, s, z)
                o = search(rows, f, N, 1, Z4R if N == 4 else None)
                print(case, j, z["kY"], s["algebra"], "rank", f, {k: len(v) for k, v in rows.items()}, "patterns", len(o), sorted({x[:4] for x in o}), flush=True)
    assert NIEMEIER
