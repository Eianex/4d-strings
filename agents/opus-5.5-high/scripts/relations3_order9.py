# ruff: noqa: E501
r"""Which A2^3 contents have an exact symmetry with one class per kind of matter and LLHuHu allowed (task relations-3).

In all of them the group of labels without hypercharge is Z^r x Z3 and the class t of W generates the Z3 (checked here), so the only prime part of a residual symmetry that W feels is 3.
A symmetry of theorem R8284 then projects onto a character chi into Z9 with chi(t) = 3.  With a_p = 1 for a pair whose mass comes from K (chi of the pair 0 instead of t),
    k = n_Q + n_d + n_8 - n_L - n_e - n_W,   l = n_Q - n_u - n_d + n_L - 3 n_8 + 2 n_W   (mod 3)
the classes are, up to hypercharge, Q = 0,  L = k + l + 1 (mod 3),  Hu = 6 - L,  Hd = 6 - 3k + L,  u = L - 3,  d = 3k - 3 - L,  e = 3k - 3 - 2L.
Scan, whole numbers only: all characters mod 3 (class of W zero there), then all their lifts mod 9; for every kind the number of fields minus partners in each class must be three in one class.
Eaten pairs are removed with the labels of the broken vectors.  Then D = 0 with the anomalous charge on the neutral fields of class 0 (linear programme, exact certificate in fractions kept apart).
Run: python FILE CACHE.jsonl OUT.jsonl [KEY,KEY or all] [MOST pairs from K] [pure]
"""

import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
from scipy.optimize import linprog

ONE, Q, U, D, L, E, HU = (0,) * 4, (0, 1, 1, 1), (1, 0, 0, -4), (1, 0, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6), (0, 0, 1, 3)
FAM = (Q, U, D, L, E)
Y6 = np.array([1, -4, 2, -3, 6])


def bar(t):
    return (t[1], t[0], t[2], -t[3])


class Content:
    def __init__(self, r):
        self.key, self.type = r["key"], [tuple(t) for t in r["type"]]
        div, w = r["div"], r["w"]
        self.tors = [i for i, d in enumerate(div) if d]
        self.free = [i for i, d in enumerate(div) if not d]
        assert [div[i] for i in self.tors] == [3] and all(w[i] == 0 for i in self.free) and w[self.tors[0]] in (1, 2)
        self.s = pow(w[self.tors[0]], -1, 3)
        self.co = np.array(r["co"], dtype=np.int64)
        self.eco = np.array(r["eaten labels"], dtype=np.int64).reshape(-1, len(div))
        self.ety = [tuple(t) for t in r["eaten"]]
        self.q, self.t = np.array(r["q"], dtype=np.int64), np.array(r["t"], dtype=np.int64)
        self.kinds, seen = [], set()
        for t in [*FAM, *sorted(set(self.type))]:
            if t != ONE and t not in seen:
                seen |= {t, bar(t)}
                self.kinds.append(t)
        self.neu = [i for i, t in enumerate(self.type) if t == ONE]

    def cols(self, t):
        """Labels of the fields of type t, and those of the vectors that eat one."""
        return self.co[[i for i, x in enumerate(self.type) if x == t]], self.eco[[i for i, x in enumerate(self.ety) if x == t]]


def flat(c, on):
    """Largest set inside ON with |v|^2 > 0 and sum |v|^2 q + Tr q = 0 for every charge, the anomalous one included; and whether it breaks as many charges as all the neutral fields. Float."""
    if not hasattr(c, "a"):
        a = np.vstack([c.q, c.t]).astype(float)
        a /= np.abs(a).max(0)
        c.a, c.full = a, int(np.linalg.matrix_rank(a[c.neu], tol=1e-8))
        c.memo = {}
    key = tuple(on)
    if key not in c.memo:
        a, b, n, p = c.a[list(on)].T, -c.a[-1], len(on), None
        if n:
            z = linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a, a, -b], b_eq=np.zeros(len(a)), bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
            if z.status == 0:
                p = [i for i, y in zip(on, z.x[:n], strict=True) if y > 1e-6]
        c.memo[key] = None if p is None else (p, int(np.linalg.matrix_rank(c.a[p], tol=1e-8)) == c.full if p else False)
    return c.memo[key]


def grid(n, p=3):
    return np.array(list(itertools.product(range(p), repeat=n)), dtype=np.int16).reshape(p**n, n)


def count(v, n):
    """Occurrences of each class: v (characters x fields) -> (characters x n)."""
    return np.stack([(v == k).sum(1) for k in range(n)], 1).astype(np.int16)


class Tree:
    """Characters as vectors over Z3 on the free generators, in a basis where each new digit is the class of the next independent field: kind by kind, few alive at a time."""

    def __init__(self, c):
        self.c, r = c, len(c.free)
        kinds = [k for k in c.kinds if k != bar(k)]
        self.order = sorted(kinds, key=lambda k: sum(len(x) for z in (k, bar(k)) for x in c.cols(z)))
        rows, self.new = [], []
        red = np.zeros((0, r), np.int64)
        for k in self.order:
            n = 0
            for v in np.vstack([x[:, c.free] for z in (k, bar(k)) for x in c.cols(z)]) % 3:
                if self.fresh(red, v):
                    red = np.vstack([red, self.reduced(red, v)])
                    rows.append(v)
                    n += 1
            self.new.append(n)
        for v in np.eye(r, dtype=np.int64):
            if self.fresh(red, v):
                red = np.vstack([red, self.reduced(red, v)])
                rows.append(v)
        self.rest = r - sum(self.new)
        self.inv = inverse3(np.array(rows))                                  # rows . x = digits  ->  x = inv . digits

    @staticmethod
    def reduced(red, v):
        v = v % 3
        for w in red:
            j = int(np.argmax(w != 0))
            v = (v - v[j] * w[j] * w) % 3
        return v

    def fresh(self, red, v):
        return bool(self.reduced(red, v).any())

    def grow(self, n, t, price, most, base=None):
        """All x (digits) whose PRICE(kind, counts), added over the kinds, is at most MOST, classes = base + (n / 3) label . x in Z_n."""
        c, x, at = self.c, np.zeros((1, 0), np.int16), 0
        paid = np.zeros(1, np.int16)
        f = n // 3
        for k, new in zip(self.order, self.new, strict=True):
            g = grid(new)
            v = {}
            at += new
            back = self.inv[:, :at].astype(np.int16)
            out, due = [], []
            for i in range(0, len(x), max(1, 200000 // len(g))):
                y = x[i : i + max(1, 200000 // len(g))]
                y = np.concatenate([np.repeat(y, len(g), 0), np.tile(g, (len(y), 1))], 1)
                z = (y @ back.T) % 3
                for w in (k, bar(k)):
                    v[w] = tuple((f * (z @ (u[:, c.free] % 3).astype(np.int16).T) % n + (0 if base is None else o)) % n for u, o in zip(c.cols(w), base[w] if base else (0, 0), strict=True))
                p = np.repeat(paid[i : i + max(1, 200000 // len(g))], len(g)) + price(k, two(v, k, n, t))
                out.append(y[p <= most])
                due.append(p[p <= most].astype(np.int16))
            x, paid = np.concatenate(out), np.concatenate(due)
            if not len(x):
                return np.zeros((0, len(c.free)), np.int16)
        g = grid(self.rest)
        x = np.concatenate([np.repeat(x, len(g), 0), np.tile(g, (len(x), 1))], 1)
        return (x @ self.inv.T.astype(np.int16)) % 3


def inverse3(m):
    n = len(m)
    a = np.c_[m % 3, np.eye(n, dtype=np.int64)]
    for i in range(n):
        j = next(j for j in range(i, n) if a[j, i])
        a[[i, j]] = a[[j, i]]
        a[i] = a[i] * a[i, i] % 3
        for z in range(n):
            if z != i:
                a[z] = (a[z] - a[z, i] * a[i]) % 3
    return a[:, n:]


def three(k, ab):
    """Three in one class and nothing else (families), nothing (other kinds)."""
    m = ab[0] - ab[1]
    return np.where(((m != 0).sum(1) == 1) & (m.max(1) == 3) if k in FAM else (m == 0).all(1), 0, 1)


def scan3(c, tree):
    return tree.grow(3, 0, three, 0)


def two(v, k, n, t):
    """Fields of the kind in each class, and partners by the class of the field they pair with in W; eaten ones off."""
    (a, ea), (b, eb) = v[k], v[bar(k)]
    idx = (t - np.arange(n)) % n
    return count(a, n) - count(ea, n), (count(b, n) - count(eb, n))[:, idx]


def net_one(v, k, n, t):
    a, b = two(v, k, n, t)
    return a - b


def cycles(a, b):
    """Least number of pairs with mass from K when A fields and B partners (N x 9, two()) are all paired, class sum t (W) or 0 (K: field x, partner x + 3); 99 if they cannot."""
    a, d = (z.reshape(-1, 3, 3).transpose(0, 2, 1) for z in (a, a - b))      # a[:, j] = a[j], a[j + 3], a[j + 6]
    p = np.stack([d[..., 0], d[..., 0] + d[..., 1], np.zeros_like(d[..., 0])], -1)
    p = p - p.min(-1, keepdims=True)                                         # the pairs from K that leave each class, least of all
    return np.where((d.sum(-1) == 0).all(1) & (p <= a).all((1, 2)), p.sum((1, 2)), 99)


def cost(k, ab):
    """Pairs from K in each choice of the class of the three families (N x 9), or N x 1 for the other kinds."""
    a, b = ab
    if k not in FAM:
        return cycles(a, b)[:, None]
    return np.stack([cycles(a - 3 * (np.arange(9) == x), b) for x in range(9)], 1)


def real(v):
    """Real kinds (octet, weak triplet): (fields with mass from K, fields without) for one list of classes: x with 3 - x in W, x with -x in K."""
    n = Counter(int(x) for x in v)
    k = lost = 0
    for x in (0, 1, 2):                                                      # cosets closed under both: brute force on at most a few fields
        f = sorted(y for y, r in n.items() for _ in range(r) if y % 3 in (x, -x % 3))
        if x == 2:
            break
        best = (99, 99)

        def go(rest, a, f=f):
            nonlocal best
            if not rest:
                best = min(best, a)
                return
            y, *r = rest
            for i in range(-1, len(r)):                                      # -1: a mass of its own
                z, q = (y, r) if i < 0 else (r[i], r[:i] + r[i + 1 :])
                t = (y + z) % 9
                go(q, (a[0] + (t not in (0, 3)), a[1] + (t == 0) * (1 if i < 0 else 2)))
        go(f, (0, 0))
        lost, k = lost + best[0], k + best[1]
    return k, lost


def light(c, tree, a0, most):
    """Lifts with three families of one class per kind that allow every Yukawa matrix and L L Hu Hu, all other pairs massive, at most MOST of them from K (the Higgs pair counts if mu is from K)."""
    a0 = a0.astype(np.int64)
    base = base9(c, a0)
    price = lambda k, m: np.maximum(cost(k, m).min(1) - (k == L), 0)  # noqa: E731  the Higgs pair can be one of them
    x = a0 + 3 * tree.grow(9, 3, price, most, base).astype(np.int64)
    out = []
    for i in range(0, len(x), 100000):
        y = x[i : i + 100000]
        val = {k: tuple((y @ u[:, c.free].T + 3 * c.s * u[:, c.tors[0]]) % 9 for u in c.cols(k)) for k in base}
        q = {k: cost(k, two(val, k, 9, 3)) for k in tree.order}
        aL, bL = two(val, L, 9, 3)
        low = sum(z.min(1) for k, z in q.items() if k != L)
        for j in np.flatnonzero(low <= most):
            extra = {k: int(z[j, 0]) for k, z in q.items() if k not in FAM and z[j, 0]}
            for cl in itertools.product(*(np.flatnonzero(q[k][j] <= most) for k in (Q, U, D, E))):
                qq, uu, dd, ee = map(int, cl)
                n = {"Q": int(q[Q][j, qq]), "u": int(q[U][j, uu]), "d": int(q[D][j, dd]), "e": int(q[E][j, ee])}
                if sum(n.values()) + sum(extra.values()) > most:
                    continue
                hu, hd = (3 - qq - uu) % 9, (3 - qq - dd) % 9
                ll = (3 - ee - hd) % 9
                if (2 * ll + 2 * hu - 3) % 9 or (hu + hd) % 9 not in (0, 3):
                    continue
                a, b = aL[j : j + 1].copy(), bL[j : j + 1].copy()
                a[0, ll] -= 3
                a[0, hd] -= 1
                b[0, (3 - hu) % 9] -= 1
                if min(a.min(), b.min()) < 0:
                    continue
                n["L"] = int(cycles(a, b)[0])
                mu = (hu + hd) % 9 == 0
                re = {str(k): real((c.cols(k)[0][:, c.free] @ y[j] + 3 * c.s * c.cols(k)[0][:, c.tors[0]]) % 9) for k in c.kinds if k == bar(k)}
                if any(v[1] for v in re.values()) or sum(n.values()) + sum(extra.values()) + sum(v[0] for v in re.values()) > most:
                    continue
                op = {"QQQL": 3 * qq + ll, "uude": 2 * uu + dd + ee, "udd": uu + 2 * dd, "QdL": qq + dd + ll, "LHu": ll + hu}
                out.append({"x": [int(v) for v in y[j]], "classes Q u d L e Hu Hd": [qq, uu, dd, ll, ee, hu, hd], "mu from K": mu, "from K": {k: v for k, v in n.items() if v} | {str(k): v for k, v in extra.items()} | {k: v[0] for k, v in re.items() if v[0]},
                            "allowed": [k for k, v in op.items() if (v - 3) % 9 == 0]})
    return out


def base9(c, a0):
    return {k: tuple((x[:, c.free] @ a0 + 3 * c.s * x[:, c.tors[0]]) % 9 for x in c.cols(k)) for k in {*c.kinds, *(bar(k) for k in c.kinds)}}


def pattern(v):
    """(s, l) with classes (Q, u, d, L, e) = s 6Y + l (0, 1, 2, 1, 1) mod 3, or None: the only reductions mod 3 of a symmetry of the theorem (l = 0 only with pairs from K)."""
    for s in range(3):
        for z in range(3):
            if all((s * int(y) + z * b - x) % 3 == 0 for y, b, x in zip(Y6, (0, 1, 2, 1, 1), v, strict=True)):
                return s, z
    return None


def main(cache, out, keys="", most="2", part="all"):
    for r in map(json.loads, open(cache)):
        if keys not in ("", "all") and r["key"] not in keys.split(","):
            continue
        t0 = time.time()
        c = Content(r)
        tree = Tree(c)
        p = scan3(c, tree).astype(np.int64)
        al, good = Counter(), {0: [], 1: [], 2: []}
        for a0 in p:
            v = [int(np.argmax(net_one({z: tuple((x[:, c.free] @ a0)[None] % 3 for x in c.cols(z)) for z in (k, bar(k))}, k, 3, 0)[0])) for k in FAM]
            z = pattern(v)
            al["none" if z is None else z[1]] += 1
            if z and (part == "all" or z[1] or not a0.any()):                # "pure": of the reductions that leave the matter alone, only the trivial one
                f = flat(c, [i for i in c.neu if not c.co[i, c.free] @ a0 % 3])
                al[f"{z[1]}: D = 0", "every charge broken" if f and f[1] else "charges left" if f else "none"] += 1
                if f:
                    good[z[1]].append(a0)
        res = {"key": c.key, "list": r["list"], "rank": len(c.free), "part": part, "mod 3": len(p), "l": {str(k): n for k, n in al.items()}, "found": []}
        tab = Counter()
        for z in (0, 1, 2):
            for a0 in good[z]:
                for y in light(c, tree, a0, int(most)):
                    v = (c.co[c.neu][:, c.free] @ np.array(y["x"]) + 3 * c.s * c.co[c.neu][:, c.tors[0]]) % 9
                    f = flat(c, [i for i, u in zip(c.neu, v, strict=True) if u == 0])
                    y["D"] = "none" if f is None else "every charge broken" if f[1] else "charges left"
                    tab[json.dumps(y["from K"], sort_keys=True), "mu K" if y["mu from K"] else "mu W", " ".join(y["allowed"]), y["D"]] += 1
                    if f and not y["allowed"]:
                        res["found"].append(y | {"zero": int((v == 0).sum()), "vevs": f[0], "class t": [i for i, u in zip(c.neu, v, strict=True) if u == 3]})
        res["seconds"] = round(time.time() - t0, 1)
        res["table"] = [[*k, v] for k, v in sorted(tab.items())]
        print({k: v for k, v in res.items() if k != "found"}, "kept", len(res["found"]), flush=True)
        with open(out, "a") as f:
            f.write(json.dumps(res) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
