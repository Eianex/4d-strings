"""Independent finite test of the criterion of Astra's R8397 (own code, nothing imported from hers).

Matrices are reduced modulo p = 2521 (p - 1 = 2520 contains every root of unity used). Reduction is
faithful on finite groups of order prime to p, so orders, products and eigenvalue
multiplicities are exact. This tests examples; the proof is on paper in reports/core-review5.md.
"""

import json
from math import gcd

import numpy as np

P = 2521


def root(n, k=1):
    g = next(a for a in range(2, P) if all(pow(a, 2520 // q, P) != 1 for q in (2, 3, 5, 7)))
    return pow(g, 2520 // n * (k % n), P)


def inv(a):
    return pow(int(a), P - 2, P)


def mat(rows, scale=1):
    return np.array(rows, dtype=np.int64) * scale % P


def diag(n, *ks):
    return np.diag([root(n, k) for k in ks]).astype(np.int64)


def det(m):
    a, b, c, d, e, f, g, h, i = (int(x) for x in m.ravel())
    return (a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)) % P


def plus_one(m):
    """Two by two matrix, completed to determinant one."""
    out = np.zeros((3, 3), dtype=np.int64)
    out[:2, :2] = m
    out[2, 2] = inv((int(m[0, 0]) * int(m[1, 1]) - int(m[0, 1]) * int(m[1, 0])) % P)
    return out


class Group:
    def __init__(self, gens):
        assert all(det(g) == 1 for g in gens)
        one = np.eye(3, dtype=np.int64)
        index, items = {one.tobytes(): 0}, [one]
        for x in items:
            for g in gens:
                y = x @ g % P
                if y.tobytes() not in index:
                    index[y.tobytes()] = len(items)
                    items.append(y)
        self.items, n = items, len(items)
        self.mul = [[index[(x @ y % P).tobytes()] for y in items] for x in items]
        self.inv = [row.index(0) for row in self.mul]
        self.trace = [int(np.trace(x)) % P for x in items]
        self.powers = []
        for x in range(n):
            ps, y = [0], x
            while y:
                ps.append(y)
                y = self.mul[y][x]
            self.powers.append(ps)
        self.spec = [self.spectrum(x) for x in range(n)]

    def spectrum(self, x):
        """Angles (numerators over the order), from the character on powers."""
        ps = self.powers[x]
        n = len(ps)
        out = []
        for j in range(n):
            m = sum(self.trace[y] * root(n, -j * k) for k, y in enumerate(ps)) * inv(n) % P
            assert m <= 3
            out += [j] * m
        assert len(out) == 3
        return n, tuple(out)

    def close(self, gens):
        seen, todo = {0}, [0]
        for x in todo:
            for g in gens:
                y = self.mul[x][g]
                if y not in seen:
                    seen.add(y)
                    todo.append(y)
        return frozenset(seen)

    def subgroups(self):
        """All subgroups, one representative per conjugacy class."""
        cyc = {frozenset(ps) for ps in self.powers}
        gen = {c: next(x for x in c if len(self.powers[x]) == len(c)) for c in cyc}
        found, reps, todo = set(), [], [frozenset([0])]
        while todo:
            s = todo.pop()
            if s in found:
                continue
            reps.append(s)
            for x in range(len(self.items)):
                found.add(frozenset(self.mul[self.mul[x][y]][self.inv[x]] for y in s))
            small = self.generators(s)
            todo += {self.close([*small, gen[c]]) for c in cyc if not c <= s} - found
        return reps

    def generators(self, s):
        gens, have = [], frozenset([0])
        for x in sorted(s, key=lambda y: -len(self.powers[y])):
            if x not in have:
                gens.append(x)
                have = self.close(gens)
        return gens

    def fixed(self, s):
        d = sum(self.trace[x] for x in s) * inv(len(s)) % P
        assert d <= 3
        return d

    def odd_core(self, s):
        """x is in the core iff its normal closure in s has odd order."""
        out = {0}
        for x in s - {0}:
            if x not in out and len(self.powers[x]) % 2:
                conj = {self.mul[self.mul[y][x]][self.inv[y]] for y in s}
                c = self.close(sorted(conj))
                if len(c) % 2:
                    out |= c
        core = self.close(sorted(out))
        assert len(core) % 2 and core == out
        return core

    def index_two(self, s):
        """Kernels of the non-trivial signs: they contain all squares."""
        base = self.close(sorted({self.mul[x][x] for x in s}))
        found, layer = set(), {base}
        while layer:
            nxt = set()
            for b in layer:
                if 2 * len(b) == len(s):
                    found.add(b)
                elif 2 * len(b) < len(s):
                    nxt |= {self.close([*self.generators(b), x]) for x in s - b}
            layer = nxt
        return found

    def crystal(self, s):
        """Rational character of 3 + 3bar on every element (necessary for a lattice of rank six)."""
        for x in s:
            n, a = self.spec[x]
            full = [*a, *((-k) % n for k in a)]
            units = [u for u in range(n) if gcd(u, n) == 1]
            if any(full.count(j) != full.count(j * u % n) for j in full for u in units):
                return False
        return True

    def facts(self, s):
        core = self.odd_core(s)
        turns = [x for x in s if self.spec[x] in ((6, (1, 1, 4)), (6, (2, 5, 5)))]
        invol = sum(self.spec[x][0] == 2 for x in s)
        scalar = any(self.spec[x] == (3, (1, 1, 1)) for x in s)
        # one stabiliser per exchange; a balance is possible iff 3 and 3bar differ on it
        chiral = [
            any(self.trace[x] != self.trace[self.inv[x]] for x in h) for h in self.index_two(s)
        ]
        return {
            "order": len(s),
            "core": len(core),
            "core_fixed": self.fixed(core),
            "scalar": scalar,
            "turns": len(turns),
            "involutions": invol,
            "crystal": self.crystal(s),
            "chiral_exchange": any(chiral),
            "seven_in_core": len(core) % 7 == 0,
            "abelian": all(self.mul[x][y] == self.mul[y][x] for x in s for y in s),
            "orders": sorted({self.spec[x] for x in s}),
        }


def library():
    w, i, z8 = root(3), root(4), root(8)
    half = inv(2)
    cyc = mat([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    swap = mat([[0, -1, 0], [-1, 0, 0], [0, 0, -1]])
    r3 = inv(w - w * w)
    v = mat([[1, 1, 1], [1, w, w * w], [1, w * w, w]], r3)
    x = mat([[1, 1, w * w], [1, w, w], [w, 1, w]], r3)
    a, b, c = ((root(7, k) - root(7, -k)) for k in (4, 2, 1))
    r7 = inv(sum(root(7, k) - root(7, -k) for k in (1, 2, 4)))
    kl = mat([[a, b, c], [b, c, a], [c, a, b]], r7)
    kl = kl if det(kl) == 1 else -kl % P
    qi = mat([[i, 0], [0, -i]])
    qj = mat([[0, 1], [-1, 0]])
    qk = qi @ qj % P
    q3 = (-np.eye(2, dtype=np.int64) + qi + qj + qk) * half % P
    octa = mat([[z8, 0], [0, inv(z8)]])  # unit quaternion of the binary octahedral group
    two = [qi, qj, q3]
    crystals = {  # field of definition: an imaginary quadratic one, so a lattice of rank six exists
        "Delta(6*6^2)": ([diag(6, 1, 5, 0), cyc, swap], 216),
        "Delta(6*4^2)": ([diag(4, 1, 3, 0), cyc, swap], 96),
        "Hessian 72x3": ([diag(3, 0, 1, 2), cyc, v, x], 216),
        "PSL(2,7)": ([diag(7, 1, 2, 4), cyc, kl], 168),
        "GL(2,3)": ([plus_one(m) for m in [*two, octa * i % P]], 48),
        "G5 (72)": ([plus_one(m) for m in [*two, np.eye(2, dtype=np.int64) * root(6) % P]], 72),
        "G8 (96)": ([plus_one(m) for m in [*two, octa * z8 % P]], 96),
        # abelian: a rational character is enough
        "Z8-I": ([diag(8, 1, 2, -3)], 8),
        "Z8-II": ([diag(8, 1, 3, -4)], 8),
        "Z12-I": ([diag(12, 1, 4, -5)], 12),
        "Z12-II": ([diag(12, 1, 5, -6)], 12),
    }
    s = diag(2, 1, 1, 0)
    outside = {  # no lattice of rank six
        "Z10": ([diag(5, 1, 1, 3), s], 10),
        "Z14": ([diag(7, 1, 2, 4), s], 14),
        "Z18": ([diag(9, 1, 2, 6), s], 18),
        "PSL(2,7) x Z3": ([diag(7, 1, 2, 4), cyc, kl, diag(3, 1, 1, 1)], 504),
        "Hessian 216x3": ([diag(3, 0, 1, 2), cyc, v, diag(9, 2, 2, 5)], 648),
    }
    return crystals, outside


def euler_z8():
    """Z8-I standard embedding: half of (1/8) sum over commuting pairs of the fixed Euler number."""
    total = 0
    for a in range(8):
        for b in range(8):
            d = gcd(a, b, 8)
            f = np.prod([4 * np.sin(np.pi * d * t / 8) ** 2 for t in (1, 2, 3)])
            total += round(float(f))
    return total // 8 // 2


def main():
    crystals, outside = library()
    out = {"groups": {}, "outside": {}}
    count = {"subgroups": 0, "even": 0, "even_with_turn": 0, "twice_odd": 0, "odd_seven_core": []}
    breaks, seen = [], set()
    for name, (gens, order) in crystals.items():
        g = Group(gens)
        assert len(g.items) == order, (name, len(g.items))
        whole = frozenset(range(order))
        out["groups"][name] = {k: v for k, v in g.facts(whole).items() if k != "orders"}
        for s in g.subgroups():
            f = g.facts(s)
            count["subgroups"] += 1
            assert f["crystal"]
            assert f["scalar"] or f["core"] in (1, 3, 7, 21)
            if f["order"] % 2:
                if f["seven_in_core"]:
                    count["odd_seven_core"].append(f["order"])
                continue
            count["even"] += 1
            turn = f["turns"] > 0
            count["even_with_turn"] += turn
            assert not f["seven_in_core"]
            assert turn == f["scalar"] == (f["core_fixed"] == 0)
            assert f["turns"] == (2 * f["involutions"] if turn else 0)
            if f["order"] % 4 == 2:
                count["twice_odd"] += 1
                assert f["chiral_exchange"] == turn
            elif f["chiral_exchange"] and not turn:
                key = (f["order"], f["abelian"], str(f["orders"]))
                if key not in seen:
                    seen.add(key)
                    breaks.append({"in": name, "order": f["order"], "abelian": f["abelian"]})
    for name, (gens, order) in outside.items():
        g = Group(gens)
        assert len(g.items) == order, (name, len(g.items))
        f = g.facts(frozenset(range(order)))
        out["outside"][name] = {k: v for k, v in f.items() if k != "orders"}
    out["count"] = count
    out["exchange_without_turn"] = sorted(breaks, key=lambda r: (r["order"], r["in"]))
    out["z8_absolute_index"] = euler_z8()
    return out


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
