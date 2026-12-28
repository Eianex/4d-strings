# ruff: noqa: E501, E731, E741
r"""Does the half turn, times a gauge element of order N, protect one Higgs pair with all masses and mixings allowed?  (task asym-planes, part 4)

Classes modulo N (N even, W has class t = N/2).  Superfields: plane state r: t + r.delta; point state p fixed by s: p.delta + (0, 0, N/2) for the three copies (this sign, opposite to the planes, is fixed by the anomalies: asym_planes_anomaly.py); an exchanged pair p, s p: t + p.delta + three times 0 and three times N/2,
plus N/4 when p.sp is odd (9 p.sp for the points): there the lift has square -1 (only strings where s exchanges two A5 or two D5; they need N multiple of 4).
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


ROOTS = "roots of colour and weak"


def start(rows, f, N):
    """All homomorphisms to Z_N that are trivial on the roots of colour and weak SU(2)."""
    s = Affine(N, f)
    for n, _, _ in rows[ROOTS]:
        s = s.impose(n, 0)
    return s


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
    B = basis(np.vstack([(U + U @ M.T) / 2, (T + T @ M.T) / 2, c, w2[None]]))
    D = np.linalg.pinv(B)
    rows, vec = {}, {}
    neutral = np.round(np.vstack([c, w2]) @ D).astype(int)              # the element must commute with colour and weak SU(2)
    for P, spread in ((U, (0, 0, 0)), (T, (1, 1, 0))):
        sp = species(P, c, w2, w)
        q = P @ M.T
        fx = np.abs(q - P).max(1) < 1e-6
        keys = {tuple(np.round(p, 2) + 0.) for p in P}
        if not all(tuple(np.round(p, 2) + 0.) in keys for p in q):
            raise ValueError("s is not a symmetry of the string")
        done = set()
        for i, a in enumerate(sp):
            key = tuple(np.round(P[i], 3) + 0.)
            if a is None or key in done:
                continue
            done.add(tuple(np.round(q[i], 3) + 0.))
            n = (P[i] + q[i]) / 2 @ D
            assert np.abs(n - np.round(n)).max() < 1e-4
            e = 9 * P[i] @ q[i]
            assert abs(e - round(e)) < 1e-3, "s is not a symmetry"
            rows.setdefault(a, []).append((np.round(n).astype(int), spread if fx[i] else (.5, .5, .5, 1.5, 1.5, 1.5) if round(e) % 2 else (0, 0, 0, 1, 1, 1), P is U))
            vec.setdefault(a, []).append([-P[i]] if fx[i] else [-P[i], -q[i]])
    rows[ROOTS] = [(n, (), True) for n in neutral]
    if full:
        return rows, len(B), vec, -3 * (U.sum(0) + T.sum(0))
    return rows, len(B)


Z4R = [(1,), (0,), (0,), (1,)]                                      # order 4: matter 1, Higgs 0, W 2; the other solutions are this one times hypercharge, the weak centre and its own square (R9402)


def state_table(m, N=2):
    """States of a stored model by species: {species: (charge vectors, matrix of g (W -> -W), sectors)}, A, neutral charge vectors that can be on (class 0)."""
    rows, _, vec, A = table(m["case"], {"x": m["x"]}, {"w": m["w"]}, full=True)
    g = np.array(m["g"])
    c, w2 = colour(m["case"].split()[0])
    S = np.vstack([c, w2])
    off = np.eye(S.shape[1]) - np.linalg.pinv(S) @ S                   # colour and weak directions are dropped: only highest weights are listed
    out, on = {}, []
    for a, r in rows.items():
        if a == ROOTS:
            continue
        P, G, sec = [], [], []
        for (n, spread, plane), v in zip(r, vec[a], strict=True):
            cl = (N // 2 + int(n @ g)) % N
            if a == "N" and any((cl + e * N / 2) % N == 0 for e in spread):
                on += v
            b = len(P)
            ph = np.exp(2j * np.pi * cl / N)
            if len(v) == 1:                                            # three copies with their own signs
                P += [v[0]] * 3
                G += [(b + c, b + c, ph * (-1)**e) for c, e in enumerate(spread)]
            else:                                                      # p, c <-> s p, c; the square is (-1)^(p.sp)
                P += [v[0]] * 3 + [v[1]] * 3
                G += [(b + c, b + (c + 3) % 6, ph * (-1 if c > 2 and spread[0] else 1)) for c in range(6)]
            sec += ["U" if plane else "T"] * (3 * len(v))
        M = np.zeros((len(P), len(P)), complex)
        for i, j, x in G:
            M[i, j] = x
        out[a] = np.array(P) @ off, M if N > 2 else M.real, sec
    return out, A, np.array(on)


def allowed(M, G, H, N=2):
    """The part of a mass matrix that g allows: sum over the powers of g with W -> -W."""
    out, X = np.zeros(M.shape, complex), M.astype(complex)
    for _ in range(N):
        out += X / N
        X = -G @ X @ H.T
    return out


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
            assert (e * t) % 1 == 0, "N must be a multiple of 4 here"
            cl = int(t + a + e * t) % N
            nd[cl if sg > 0 else (t - cl) % N] -= sg
        yield from assign(s2, todo[:j] + todo[j + 1:], nd, N)


def items(rows, x):
    return [(i, 1) for i in rows.get(x, [])] + [(i, -1) for i in rows.get("~" + x, [])]


def search_colour(rows, f, N, only=None, split=False):
    """Every solution for the coloured states and the doublets: (q, hu, hd, l, Affine).  split: two families of d in the class of the down masses, one in the other."""
    t = N // 2
    dub = [(i, 1) for i in rows.get("L or H_d", [])] + [(i, -1) for i in rows.get("H_u", [])]
    R = only or [range(N)] * 4                                         # q, hu, hd, l
    for q in R[0]:
        for s1 in assign(start(rows, f, N), items(rows, "Q"), Counter({q: 3}), N):
            for hu in R[1]:
                for hd in R[2]:
                    if (hu + hd - t) % N == 0:
                        continue
                    for s2 in assign(s1, items(rows, "u"), Counter({(t - q - hu) % N: 3}), N):
                        for s3 in assign(s2, items(rows, "d"), Counter({(t - q - hd) % N: 2, (-q - hd) % N: 1}) if split else Counter({(t - q - hd) % N: 3}), N):
                            for l in R[3]:
                                if (l + hu - t) % N == 0:              # L H_u must not be allowed either
                                    continue
                                need = Counter({l: 3})
                                need[hd] += 1
                                need[(t - hu) % N] -= 1
                                for s4 in assign(s3, dub, need, N):
                                    yield q, hu, hd, l, s4


def search(rows, f, N, limit=50, only=None, split=False):
    """Class patterns with the charged singlets included (one solution for each solution of the rest)."""
    t, out = N // 2, []
    for q, hu, hd, l, s4 in search_colour(rows, f, N, only, split):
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
                try:
                    rows, f = table(case, s, z)
                except ValueError as err:
                    print(case, j, z["kY"], err)
                    continue
                if N % 4 and any(e % 1 for v in rows.values() for i in v for e in i[1]):
                    continue
                o = search(rows, f, N, 1, [(0,), range(N), range(N), range(N)])   # Q at class 0: hypercharge freedom
                print(case, j, z["kY"], s["algebra"], "rank", f, {k: len(v) for k, v in rows.items() if k != ROOTS}, "patterns", len(o), sorted({x[:4] for x in o}), flush=True)
    assert NIEMEIER
