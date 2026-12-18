# ruff: noqa  (scratch)
"""All-order source classification of a kernel-1 support. For a term ψ·Πφ^n (or several non-vev
fields) the gauge-invariant completions form one tower n = n1 + t n0 (t >= 0). The congruence part
of the rules (twist mod 6; h_total integral; the A2 congruences x, y = 0 mod 6, x + y + z = 0 and
total = 0 mod 3) depends only on t mod 6, because I = Πφ^n0 shifts every quantity linearly. So a
tower whose six residue classes all fail a congruence is dead at every order (exact). Inequalities
(h >= 1, the A2 counts, the D4 right sums) are checked on the members up to degree DMAX."""
from math import ceil
from fractions import Fraction as Fr
import strings4d.rigid_wl_three as T
from strings4d.a8_balance import right_sums

def h_tot(vs):
    return tuple(map(sum, zip(*(v.scalar_h for v in vs))))

def need_of(vs):
    return tuple(-sum(row) for row in zip(*(v.right for v in vs)))

def congruence(tw, h, need):
    """None if every congruence passes, else the name of the first failing one."""
    if tw % 6: return 'twist'
    if not all(Fr(x).denominator == 1 for x in h): return 'h-frac'
    x, y, z = need[:3]
    if x + y + z or x % 6 or y % 6: return 'A2-cong'
    second = int(h[1]) - 1
    if (second + y // 6 - x // 6) % 3: return 'A2-mod3'
    return None

def full(h, need, D4=True):
    """Inequality part (assumes the congruences pass)."""
    if not all(x >= 1 for x in h): return 'h<1'
    first, second, third = (int(x) - 1 for x in h)
    x, y, z = need[:3]
    total = second + y // 6 - x // 6
    if min(total // 3, total // 3 - y // 6, total // 3 + x // 6) < 0: return 'A2-count'
    if D4 and (0, 0, 0) + tuple(need[3:]) not in right_sums((first, 0, third)): return 'D4'
    return 'pass'

class K1:
    def __init__(self, cm, verts, S, n0, extra_basis=()):
        self.cm, self.S, self.n0 = cm, list(S), list(n0)
        self.vs = verts
        self.vS = [verts[s][0] for s in S]
        assert all(sum(k * s[j] for k, s in zip(n0, S)) == 0 for j in range(22)) and min(n0) > 0
        self.extra = list(extra_basis)   # unbroken simple roots + Y, for multiplet-level terms

    def tower(self, q):
        """first non-negative integral n with sum n s = -q (+ integral combination of extra with
        the Y coefficient 0 when extra is given); None if none."""
        S, n0 = self.S, self.n0
        k = len(S)
        cols = [tuple(s[j] for s in S) + tuple(b[j] for b in self.extra) for j in range(22)]
        sol = T.solve_affine([(cols[j], -q[j]) for j in range(22)], k + len(self.extra))
        if sol is None: return None
        npart, nb = sol
        if self.extra:
            # kernel must be (n0, 0) only
            c = npart[k:]
            for b in nb:
                assert all(x == 0 for x in b[k:])
            if self.extra and (c[-1] != 0 or any(x.denominator != 1 for x in c[:-1])):
                # c is determined up to nothing; allow shifting along n0 only
                return None
            npart = npart[:k]
        j = min(range(k), key=lambda i: n0[i])
        for m in range(n0[j]):
            t = (m - npart[j]) / n0[j]
            if all((a + t * b).denominator == 1 for a, b in zip(npart, n0)):
                tmin = max(-a / b for a, b in zip(npart, n0))
                tt = t + ceil(tmin - t)
                return [int(a + tt * b) for a, b in zip(npart, n0)]
        return None

    def member(self, fields, n):
        cm = self.cm
        vv = [self.vs[q][0] for q in fields] + [v for v, c in zip(self.vS, n) for _ in range(c)]
        tw = sum(cm.twist[q] for q in fields) + sum(cm.twist[s] * c for s, c in zip(self.S, n))
        return len(vv), tw, h_tot(vv), need_of(vv)

    def classify(self, fields, n1, dmax=40, D4=True, min_vevs=2):
        """('dead', None) if every residue class fails a congruence; else ('pass', degree) for the
        first fully passing member of degree <= dmax, or ('alive', classes) if none passes there."""
        alive = []
        for r in range(6):
            n = [a + r * b for a, b in zip(n1, self.n0)]
            d, tw, h, need = self.member(fields, n)
            if congruence(tw, h, need) is None:
                alive.append(r)
        if not alive: return 'dead', None
        t = 0
        while True:
            n = [a + t * b for a, b in zip(n1, self.n0)]
            d, tw, h, need = self.member(fields, n)
            if d > dmax: break
            if sum(n) >= min_vevs and t % 6 in alive and (len(fields) + sum(n) != 3 or self.hsum3(fields, n)):
                if full(h, need, D4) == 'pass': return 'pass', d
            t += 1
        return 'alive', alive

    def hsum3(self, fields, n):
        cm = self.cm
        fs = list(fields) + [s for s, c in zip(self.S, n) for _ in range(c)]
        return tuple(map(sum, zip(*(cm.hmom[q] for q in fs)))) == (1, 1, 1)
