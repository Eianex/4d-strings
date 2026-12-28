# ruff: noqa: E501, E741
r"""Element of order 2 and hypercharge together, three-line models (task planes-fraction).

For every (model, g) that passes planes_fraction_even: Y is any vector orthogonal to colour and the weak force, and every net charge must cancel INSIDE ITS CLASS OF g, except
    pattern A:  Q, d, L, e, H_d even, u, H_u odd        (H_u light by symmetry; the four light doublets of 6Y = -3 share one class)
    pattern B:  Q, u, L, H_u even, d, e, H_d odd        (only useful inside a larger order: L H_u is allowed)
up to the centre of the weak force.  Complete backtracking, no limit on k_Y.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE EVEN.json OUT.json [STOP]
"""

import json
import sys
import time
from collections import Counter

import numpy as np
import origin16_hyper as OH
import planes_fraction_even as PE
import wminus_hyper as H
import wminus_hyper_all as HA

PR = H.PR
A = {("3b", 1): {-4: 3}, ("3b", 0): {2: 3}, ("2", 1): {3: 1}, ("2", 0): {-3: 4}, ("1", 0): {6: 3}, ("1", 1): {}}
B = {("3b", 0): {-4: 3}, ("3b", 1): {2: 3}, ("2", 1): {-3: 1}, ("2", 0): {-3: 2}, ("1", 1): {6: 3}, ("1", 0): {}}


class Pair(HA.All):
    """Same search with the kinds split by the class of g."""

    def __init__(self, net, dim, want, stop):
        self.dim, self.nodes, self.want = dim, 0, want
        self.start = [(k, (*c, 0), n) for (k, c), n in net.items()]
        self.found, self.seen, self.stop = [], set(), stop

    def reduce(self, fs):
        tot = Counter()
        for k, c, n in fs:
            c, s = H.norm_form(k[0], c)
            if any(c) or k[0] == "3b":
                tot[k, c] += s * n
        return {x: n for x, n in tot.items() if n}

    def ok(self, tot):
        free, have = Counter(), {}
        for (k, c), n in tot.items():
            if any(c[:-1]):
                free[k] += abs(n)
            else:
                v = c[-1] if c[-1] < PR // 2 else c[-1] - PR
                have.setdefault(k, {})[v] = n
        for k, w in self.want.items():
            h, need = dict(have.get(k, {})), 0
            for v, n in w.items():
                x = h.pop(v, 0) - (h.pop(-v, 0) if k[0] != "3b" else 0)
                need += abs(n - x)
            need += sum(map(abs, h.values()))
            if need > free[k]:
                return False
        return True

    def run(self, tot=None, eqs=()):
        k = self.key(eqs)
        if k in self.seen:
            return None
        self.seen.add(k)
        self.nodes += 1
        if self.nodes > self.stop:
            return "cap"
        if not self.ok(tot):
            return None
        free = {}
        for (kk, c), n in tot.items():
            if any(c[:-1]):
                free.setdefault(kk, []).append((c, n))
        if not free:
            self.found.append(k)
            return None
        kd = min(free, key=lambda x: len(free[x]))
        two = kd[0] != "3b"
        c0, n0 = max(free[kd], key=lambda x: (abs(x[1]), x[0]))
        v = list(self.want[kd])
        opts = {(*c0[:-1], (c0[-1] - x) % PR) for x in [*v, *([-x for x in v] + [0] if two else [])]}
        for x, c in tot:
            if x == kd and c != c0:
                for s in (1, -1) if two else (1,):
                    eq = tuple((x1 - s * y) % PR for x1, y in zip(c0, c, strict=True))
                    if (two or tot[x, c] * n0 < 0) and any(eq[:-1]):
                        opts.add(eq)
        for eq in sorted(opts):
            if self.run(self.sub(tot, eq), (*eqs, eq)) == "cap":
                return "cap"
        return None


def net(S, i, basis):
    """{((kind, class), 6 p.basis): net copies} and the form of the plane Q; None if Q pairs do not cancel."""
    x = np.rint(6 * S.p @ basis.T).astype(int)
    c = S.z @ S.a[i] % 2
    out, Q = Counter(), Counter()
    for a, b, k, g in zip(map(tuple, S.lab.tolist()), x.tolist(), S.m.tolist(), c.tolist(), strict=True):
        if a in OH.KD:
            kd, s = OH.KD[a]
            f = tuple(s * y for y in b)
            if kd == "32":
                Q[g, f] += s * k
            else:
                out[(kd, g), f] += s * k
    Q = {k: n for k, n in Q.items() if n}
    if len(Q) != 1:
        return None
    (q, form), _ = next(iter(Q.items()))
    return {((k[0], (k[1] + q) % 2 if k[0] == "2" else k[1]), f): n for (k, f), n in out.items() if n}, form


def solve(S, i, want, stop):
    basis = H.null_int(OH.SM)
    r = net(S, i, basis)
    if r is None:
        return basis, None, False
    n, form = r
    s = Pair(n, len(basis), want, stop)
    e = tuple(v % PR for v in OH.eq(form, 1))
    if not any(e[:-1]):
        return basis, None, False
    e = s.key((e,))[0]
    return basis, s, s.run(s.sub(s.reduce(s.start), e), (e,)) == "cap"


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    stop = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
    out, res, t0 = [], Counter(), time.time()
    for j, m in enumerate(json.load(open(sys.argv[1]))):
        if not m["elements"][2]:
            continue
        S = PE.Colour(np.array(m["w"]) / 2)
        for i in S.passing()[2].nonzero()[0]:
            for name, want in (("A", A), ("B", B)):
                basis, s, cap = solve(S, i, want, stop)
                res[name, "Q" if s is None else "cap" if cap else "found" if s.found else "none"] += 1
                for k in s.found if s else ():
                    y, ky = HA.least(basis, k)
                    out.append({"model": j, "class": m["class"], "w": m["w"], "element": S.a[i].tolist(), "pattern": name, "Y": [str(v) for v in y], "k_Y": str(ky), "free": len(basis) - len(k)})
                    print("FOUND", j, m["class"], name, ky, "free", len(basis) - len(k), flush=True)
        if j % 20 == 0:
            print(j, dict(res), f"{time.time() - t0:.0f}s", flush=True)
            json.dump(out, open(sys.argv[2], "w"))
    json.dump(out, open(sys.argv[2], "w"))
    print(dict(res))
