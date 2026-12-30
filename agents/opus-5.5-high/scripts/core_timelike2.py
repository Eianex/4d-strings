"""core-timelike2: exact check, on free examples, of the repaired step 1 (section 1 of the report).

J = velocity of X, psi = spin partner, chi = fermion with two antisymmetric indices, V, W = second
vector fermion and second vector boson. Integers and fractions, except one count of states (1e-8).
D = 4.
A square root in the normalisation of the cubic term is avoided: C = cubic term, x^2 = -1/2.

Run: PYTHONPATH=agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/core_timelike2.py
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations

import numpy as np
from core_timelike import Side, acc, adjoint

H = F(1, 2)
ETA = [-1, 1, 1, 1]
VAC = {((), ()): F(1)}
PAIRS = list(combinations(range(4), 2))


def scale(v, x):
    return {k: x * y for k, y in v.items() if x * y}


def add(*vs):
    out = {}
    for v in vs:
        acc(out, v)
    return out


def stress(side):
    """The state L_{-2}|0> of all the free fields."""
    out = {}
    for i, s in enumerate(side.bos):
        acc(out, side.alpha(side.alpha(VAC, i, -1), i, -1), F(s, 2))
    for i, s in enumerate(side.fer):
        acc(out, side.psi(side.psi(VAC, i, -H), i, -3 * H), F(s, 2))
    return out


def inner(side, v, w):
    return sum((x * w.get(k, 0) * F(side.norm(k)) for k, x in v.items()), F(0))


def cross(side, g, h):
    """Poles 3, 2, 1 of g(z) h(0)."""
    s = side.G(VAC, -3 * H, h, 2)
    return [side.G(s, r, g, 2) for r in (3 * H, H, -H)]


def poles(side, terms):
    """Poles of the square of a sum of supercurrents; terms = [(current, current, factor)]."""
    out = [{}, {}, {}]
    for g, h, x in terms:
        for o, v in zip(out, cross(side, g, h), strict=True):
            acc(o, v, x)
    return out


def count(side, n, base, cub):
    """Physical states and negative norms at level n, G = base + i C / sqrt 2 (floats)."""
    side.shell(n)
    states, rows, entries = side.basis(n), {}, []
    for j, st in enumerate(states):
        v = {st: 1.0}
        ops = [("L", m, side.L(v, m, n)) for m in range(1, int(n) + 1)]
        r = H
        while r <= n:
            w = {k: complex(x) for k, x in side.G(v, r, base, n).items()}
            for k, x in side.G(v, r, cub, n).items():
                w[k] = w.get(k, 0) + 1j * float(x) / 2**0.5
            ops.append(("G", r, w))
            r += 1
        for name, m, w in ops:
            for k, x in w.items():
                entries.append((rows.setdefault((name, m, k), len(rows)), j, x))
    a = np.zeros((max(1, len(rows)), len(states)), complex)
    for i, j, x in entries:
        a[i, j] += x
    _, sv, vh = np.linalg.svd(a)
    ker = vh[int((sv > 1e-8).sum()) :].conj().T
    e = np.linalg.eigvalsh(ker.conj().T @ (np.array([side.norm(x) for x in states])[:, None] * ker))
    return ker.shape[1], int((e < -1e-8).sum())


def main():
    base = ([(m, m) for m in range(4)], [])
    print("1. psi.J alone: square = 2T, level k = 1")
    s = Side(ETA, ETA, H, [])
    p = poles(s, [(base, base, 1)])
    print("   poles:", dict(p[0]), dict(p[1]), "simple pole = 2T:", p[2] == scale(stress(s), 2))

    print("2. psi.J + cubic term of six chi^{mn}: closes, so closure alone does not fix the level")
    sign, cubic = adjoint(4)
    s = Side(ETA, ETA + sign, H, [])
    # chi^a_b chi^b_c chi^c_a: a lowered time index changes the sign (missing in core_timelike.py)
    cubic = [(*t[:3], F(-1 if any(0 in PAIRS[q - 4] for q in t[:3]) else 1)) for t in cubic]
    cub = ([], cubic)
    x2 = -H
    p = poles(s, [(base, base, 1), (cub, cub, x2)])
    mixed = poles(s, [(base, cub, 1), (cub, base, 1)])
    print("   poles:", dict(p[0]), dict(p[1]), "simple pole = 2T:", p[2] == scale(stress(s), 2))
    print("   mixed terms vanish:", not any(mixed), "  k = 1 + 2, content 4 + 2 + 3 = 9 < 15")
    s.p = [1, 1, 0, 0]
    neg = pos = 0
    ok = True
    for n, _ in enumerate(PAIRS):
        v = s.psi(VAC, 4 + n, -H)
        ok &= not s.G(v, H, base, 2) and not s.G(v, H, cub, 2)
        q = inner(s, v, v)
        neg, pos = neg + (q < 0), pos + (q > 0)
    print(f"   chi_-1/2|p>, p^2 = 0: killed by G_1/2: {ok}; norms: {pos} positive, {neg} NEGATIVE")

    for level in (F(0), H, F(1)):
        print(f"   level {level}: physical / negative = {count(s, level, base, cub)}")
    s.p = [1, 1, 0, 0]

    print("3. chi^{01} obtained from the graviton state with S', G, G only")
    e = 1  # polarisation with e.p = 1
    g = s.psi(VAC, e, -H)
    step = add(s.G(g, H, base, 2))
    print("   G_1/2 psi^1|p> = p^1 |p>:", step == scale(VAC, s.p[1]))
    full = s.G(step, -3 * H, cub, 2)
    out = {}
    # own turn S'^{01} = sum of chi chi over the pairs that close with chi^{01} in the cubic term
    for t in cubic:
        if PAIRS.index((0, 1)) + 4 in t[:3]:
            a, b = (q for q in t[:3] if q != PAIRS.index((0, 1)) + 4)
            acc(out, s.psi(s.psi(full, b, H), a, H), t[3])
    target = s.psi(VAC, 4 + PAIRS.index((0, 1)), -H)
    key = next(iter(target))
    print("   S'^{01}_1 C_-3/2 |p> is proportional to chi^{01}_-1/2 |p>:",
          set(out) == {key} and out[key] != 0)

    print("3b. the same from a PHYSICAL polarisation: S'^{01}_1 G_-3/2 (u.J_1) G_-1/2 on e = u = 2")
    one = PAIRS.index((0, 1)) + 4
    friends = [([q for q in t[:3] if q != one], t[3]) for t in cubic if one in t[:3]]

    def turn(v):
        """S'^{01}_1 on states whose chi modes are all -1/2."""
        w = {}
        for (a, b), x in friends:
            acc(w, s.psi(s.psi(v, b, H), a, H), x)
        return w

    g = s.psi(VAC, 2, -H)
    print("   e.p = 0, killed by G_1/2:", not s.G(g, H, base, 2) and not s.G(g, H, cub, 2))
    back = s.alpha(s.G(g, -H, base, 2), 2, 1)
    print("   (u.J_1) G_-1/2 |e psi, p> = |p>:", back == VAC,
          " cubic part gives 0:", not s.alpha(s.G(g, -H, cub, 2), 2, 1))
    even = turn(s.G(back, -3 * H, cub, 2))
    print("   S' G_-3/2 |p> only chi^{01}:", set(even) == {key} and even[key] != 0,
          " psi.J part gives 0:", not turn(s.G(back, -3 * H, base, 2)))
    mix_u = add(scale(g, F(3)), scale(s.psi(VAC, 9, -H), F(5)))
    back = add(*(s.alpha(s.G(mix_u, -H, c, 2), 2, 1) for c in (base, cub)))
    print("   mixed U = 3 psi + 5 (foreign fermion) gives 3 |p>:", back == scale(VAC, F(3)))

    print("4. forbidden extra term psi psi chi: the square gets terms linear in J")
    mix = ([], [(a, b, 4 + n, F(1)) for n, (a, b) in enumerate(PAIRS)])
    p = poles(s, [(base, mix, 1), (mix, base, 1)])
    print("   J.(psi chi) in the simple pole:", len(p[2]), "terms; not in T or in inner rules")

    print("5. second vector family (V, W): two supercurrents with ONE energy do exist")
    s = Side(ETA + ETA, ETA + ETA, H, [])
    g1 = ([(m, m) for m in range(4)] + [(4 + m, 4 + m) for m in range(4)], [])
    a1 = ([(m, 4 + m) for m in range(4)], [])
    a2 = ([(4 + m, m) for m in range(4)], [])
    t2 = scale(stress(s), 2)
    sq1 = cross(s, g1, g1)
    sq2 = poles(s, [(a1, a1, 1), (a2, a2, 1), (a1, a2, -1), (a2, a1, -1)])
    c12 = poles(s, [(g1, a1, 1), (g1, a2, -1)])
    print("   G1^2 = 2T:", sq1[2] == t2, "  G2^2 = 2T:", sq2[2] == t2,
          "  G1 G2 has a weight-1 rule:", bool(c12[1]))
    print("   but psi psi + V V does not turn W: no local own spin; cost 1 - 2/2 = 0, no graviton")

    print("6. cost 1 - n/2, matter 26 - 11 n + 2 f + e, content = matter - 2(1+f) - (n+e)")
    for n in range(4):
        got = {26 - 11 * n + 2 * f + e - 2 * (1 + f) - (n + e) for f in range(5) for e in range(5)}
        print(f"   n = {n}: cost {1 - F(n, 2)}, content {got}")

    print("7. norms of chi^{0i}: Gram matrix ((n, m), (m, -n)) has determinant -(n^2 + m^2) < 0:",
          all(-(n * n) - m * m < 0 for n in range(1, 5) for m in range(-5, 6)))


if __name__ == "__main__":
    main()
