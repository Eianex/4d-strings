"""core-spinrule: do boosts fix the content and the cost of each side of a closed string?

One side in light-cone gauge at zero transverse momentum: positions X^i, own fermions,
an interior. The boost turns i into the longitudinal direction with

    A^i = sum_m (1/m) (a^i_-m L_m - L_-m a^i_m) + sum_r (psi^i_-r G_r - G_-r psi^i_r)

and closure asks [A^1, A^2] = -2 (N - a) J^12 on every state (both sides anti-Hermitian
conventions, checked below). Everything is exact (fractions), in a Fock space of free
fields. Part 1 tests the rule c = 12 (2 - k), a = c/24. Part 2 tests the whole
operator identity for the superstring in D = 4 and controls that must fail. Part 3
prints the possible sides.

Run: python agents/opus-5.5-high/scripts/core_spinrule.py
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement

HALF = F(1, 2)

# A state is (bosons, fermions): sorted tuples of (field, mode) with mode > 0 meaning
# the creator a_-mode or psi_-mode. A vector is {state: Fraction}.


def add(v, w, x=1):
    for s, y in w.items():
        z = v.get(s, 0) + x * y
        if z:
            v[s] = z
        else:
            v.pop(s, None)
    return v


def alpha(vec, i, n):
    """a^i_n acting on vec; a_0 = 0."""
    out = defaultdict(F)
    if n == 0:
        return {}
    for (b, f), x in vec.items():
        if n < 0:
            out[(tuple(sorted((*b, (i, -n)))), f)] += x
        else:
            m = b.count((i, n))
            if m:
                lst = list(b)
                lst.remove((i, n))
                out[(tuple(lst), f)] += x * m * n
    return {s: x for s, x in out.items() if x}


def psi(vec, i, r):
    out = {}
    for (b, f), x in vec.items():
        key = (i, abs(r))
        if r < 0:
            if key in f:
                continue
            pos = sum(1 for k in f if k < key)
            new = (*f[:pos], key, *f[pos:])
        else:
            if key not in f:
                continue
            pos = f.index(key)
            new = f[:pos] + f[pos + 1 :]
        out[(b, new)] = out.get((b, new), 0) + (-x if pos % 2 else x)
    return out


def level(vec):
    return max((sum(m for _, m in b) + sum(m for _, m in f) for b, f in vec), default=F(0))


def halves(top):
    r = HALF
    while r <= top:
        yield r
        r += 1


def vir(vec, n, nb, nf):
    """L_n, n != 0, of nb bosons and nf fermions."""
    out, top = {}, level(vec)
    reach = int(top) + abs(n) + 1
    for i in range(nb):
        for m in range(-reach, reach + 1):
            if m == 0 or n - m == 0:
                continue
            lo, hi = sorted((m, n - m))
            add(out, alpha(alpha(vec, i, hi), i, lo), HALF)
    for i in range(nf):
        r = -F(reach) - HALF
        while r <= reach + 1:
            s = n - r
            if s > r:  # psi_r psi_s with the larger mode first on the state
                add(out, psi(psi(vec, i, s), i, r), (s - r) / 2)
            r += 1
    return out


def sup(vec, r, pairs):
    """G_r = sum over pairs (boson, fermion) of a_n psi_(r-n)."""
    out = {}
    reach = int(level(vec)) + int(abs(r)) + 2
    for i, j in pairs:
        for n in range(-reach, reach + 1):
            if n:
                add(out, alpha(psi(vec, j, r - n), i, n))
    return out


def orbital(vec, i, nb, nf):
    out = {}
    for m in range(1, int(level(vec)) + 1):
        add(out, alpha(vir(vec, m, nb, nf), i, -m), F(1, m))
        add(out, vir(alpha(vec, i, m), -m, nb, nf), -F(1, m))
    return out


def own(vec, blocks):
    """sum over (own fermion, pairs of its supercurrent, sign)."""
    out = {}
    for j, pairs, sign in blocks:
        for r in halves(level(vec)):
            add(out, psi(sup(vec, r, pairs), j, -r), sign)
            add(out, sup(psi(vec, j, r), -r, pairs), -sign)
    return out


def spin(vec, copies):
    """J^12: orbital part and own part of the listed fermion pairs."""
    out = {}
    for n in range(1, int(level(vec)) + 1):
        add(out, alpha(alpha(vec, 1, n), 0, -n), F(1, n))
        add(out, alpha(alpha(vec, 0, n), 1, -n), -F(1, n))
    for p, q in copies:
        for r in halves(level(vec)):
            add(out, psi(psi(vec, q, r), p, -r))
            add(out, psi(psi(vec, p, r), q, -r), -1)
    return out


def basis(top, nb, nf):
    """All monomials of level <= top."""
    modes = [("b", i, F(n)) for i in range(nb) for n in range(1, int(top) + 1)]
    modes += [("f", i, r) for i in range(nf) for r in halves(top)]
    for size in range(int(2 * top) + 1):
        for c in combinations_with_replacement(modes, size):
            if sum(x[2] for x in c) > top:
                continue
            f = tuple(sorted((i, r) for t, i, r in c if t == "f"))
            if len(set(f)) == len(f):
                yield tuple(sorted((i, int(n)) for t, i, n in c if t == "b")), f


def failures(top, a, nb, nf, blocks1, blocks2, copies):
    bad = total = 0
    first = None
    for s in basis(top, nb, nf):
        v = {s: F(1)}
        total += 1
        one = add(orbital(v, 0, nb, nf), own(v, blocks1))
        two = add(orbital(v, 1, nb, nf), own(v, blocks2))
        res = add(orbital(two, 0, nb, nf), own(two, blocks1))
        add(res, add(orbital(one, 1, nb, nf), own(one, blocks2)), -1)
        add(res, spin(v, copies), 2 * (level(v) - a))
        if res:
            bad += 1
            first = first or s
    return bad, total, first


def fmt(state):
    if state is None:
        return "-"
    b, f = state
    return " ".join([f"a{i}[-{n}]" for i, n in b] + [f"psi{i}[-{r}]" for i, r in f]) or "vacuum"


def residual(n, c, k):
    """Matrix element of closure between a^1_-n|0> and a^2_-n|0>, by hand (report, section 2)."""
    return (c / 12 + k - 2) * n**3 + 2 * n**2 - c * n / 12


def part1():
    print("PART 1. closure between a^1_-n|0> and a^2_-n|0>, any content c and own level k")
    print(
        "   Fock space with nb bosons and k pairs of own fermions, no supercurrent of the interior"
    )
    for nb, k in ((2, 0), (5, 0), (2, 1), (4, 1), (2, 2), (3, 3)):
        nf = 2 * k
        c = F(nb) + F(nf, 2)
        b1 = [(2 * p, [(1, 2 * p + 1)], 1) for p in range(k)]
        b2 = [(2 * p + 1, [(0, 2 * p)], 1) for p in range(k)]
        ok = True
        for n in (1, 2, 3):
            v = {(((1, n),), ()): F(1)}
            one = add(orbital(v, 0, nb, nf), own(v, b1))
            two = add(orbital(v, 1, nb, nf), own(v, b2))
            res = add(orbital(two, 0, nb, nf), own(two, b1))
            add(res, add(orbital(one, 1, nb, nf), own(one, b2)), -1)
            got = -res.get((((0, n),), ()), F(0)) * n  # times the norm n
            ok &= got == residual(F(n), c, F(k))
        print(f"   nb={nb} k={k} c={c}: formula of the report holds for n=1,2,3: {ok}")
    print("   closure needs residual = 2 n (n - a) for all n:  c/12 + k = 2  and  a = c/24")


def part2():
    print("PART 2. the whole identity [A^1, A^2] = -2 (N - a) J^12 on every state up to a level")
    full = [(i, i) for i in range(8)]
    pair = [(0, 1)]

    def show(name, top, a, nb, nf, b1, b2, copies):
        bad, total, first = failures(F(top), a, nb, nf, b1, b2, copies)
        print(f"   {name}: {bad} of {total} states fail; first: {fmt(first)}", flush=True)

    show("bosons, 24, a=1, level<=2", 2, F(1), 24, 0, [], [], [])
    show("bosons, 23, a=1, level<=2", 2, F(1), 23, 0, [], [], [])
    show(
        "superstring, 2 own + 6 inner, a=1/2, level<=2",
        2,
        HALF,
        8,
        8,
        [(0, full, 1)],
        [(1, full, 1)],
        pair,
    )
    show("same, one inner pair less", 2, HALF, 7, 7, [(0, full[:7], 1)], [(1, full[:7], 1)], pair)
    show(
        "same content, no inner supercurrent, level<=3/2",
        F(3, 2),
        HALF,
        8,
        8,
        [(0, full[:2], 1)],
        [(1, full[:2], 1)],
        pair,
    )
    x = full[:2]
    p, q = full[2:5], full[5:]
    show(
        "same content, two inner currents G1 (3) and G2 (3), level<=2",
        2,
        HALF,
        8,
        8,
        [(0, x + p, 1), (1, q, 1)],
        [(1, x + p, 1), (0, q, -1)],
        pair,
    )


def part3():
    print("PART 3. sides: a cost, k = 2 - 2a, c = 24a, least cost 1/(2k) of own helicity one")
    names = {
        F(1): "bosons",
        HALF: "with spin partners",
        F(1, 3): "fractional, K=4",
        F(1, 5): "fractional, K=8",
        F(1, 6): "cost 1/6",
        F(3, 4): "content 18",
        F(1, 4): "content 6",
    }
    for a, name in names.items():
        k = 2 - 2 * a
        if k == 0:
            verdict = "own helicity none; the vibration of a position costs 1 = a: allowed"
        else:
            low = 1 / (2 * k)
            verdict = f"needs {low} against {a}: " + ("allowed" if low <= a else "EXCLUDED")
        print(f"   a={a} k={k} c={24 * a} ({name}): {verdict}")
    print("   fractional superstrings a=2/(K+2): 1 - 2ak = (K-2)^2/(K+2)^2")
    for big in range(2, 17):
        a = F(2, big + 2)
        assert 1 - 2 * a * (2 - 2 * a) == F((big - 2) ** 2, (big + 2) ** 2)
        assert 24 * a == F(16, big) * F(3 * big, big + 2)
    print("   checked for K = 2..16, with content (D-2) 3K/(K+2) = 24a at D = 2 + 16/K")


if __name__ == "__main__":
    part1()
    part2()
    part3()
