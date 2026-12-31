"""core-threepulls: what a massless spin 3/2 wave fixes on the side of content 12.

Exact fractions. The hand steps (pull -> local field S of weight 1/2) are in
reports/core-threepulls.md; here only the consequences and the controls.
Run: python agents/opus-5.5-high/scripts/core_threepulls.py
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product

H = F(1, 2)


def dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True)), F(0))


def project(v, basis):
    """Norm of the projection of v on the span of basis (Gram-Schmidt)."""
    ortho = []
    for b in basis:
        for o in ortho:
            c = dot(b, o) / dot(o, o)
            b = [x - c * y for x, y in zip(b, o, strict=True)]
        if dot(b, b):
            ortho.append(b)
    return sum((dot(v, o) ** 2 / dot(o, o) for o in ortho), F(0))


def part1():
    print("1. The current J left over by S (own spin of level 1, S has spin 1/2)")
    # K = S*S has level 1; <s,K> = spin of S = 1/2.
    ss, kk, sk = F(1), F(1), H
    jj = kk - sk**2 / ss
    q_s = kk - sk * sk / ss
    scale = F(3, 2) / q_s
    print(f"   K - s/2: norm {jj}, charge of S {q_s}")
    print(f"   scaled so that S has charge 3/2: factor {scale}, level {scale**2 * jj}")
    print(f"   weight of S: spin {sk**2 / 2} + J {q_s**2 / (2 * jj)} = 1/2")


def part2():
    print("2. D = 4: every massless right state, s + q odd (S returns equal)")
    for sign, name in ((1, "S returns equal"), (0, "S returns with a sign (M50 type)")):
        print(f"   {name}")
        for s2 in range(0, 4):
            s = F(s2, 2)
            for m in range(-8, 9):
                q = m + F(s2 % 2, 2)
                if (s + q - sign) % 2:
                    continue
                cost = s * s / 2 + q * q / 6
                if cost <= H:
                    print(f"     spin {s!s:>3} charge {q!s:>4} price {cost!s:>4} rest {H - cost}")


def part3():
    print("3. D = 4, N waves of spin 3/2: price = N/8 + mean^2 / (2 (1 - N/4))")
    for n in range(0, 6):
        left = 1 - F(n, 4)
        if left < 0:
            print(f"   N = {n}: level left {left} < 0, impossible")
            continue
        rows = []
        for s0 in (F(m, 2) for m in range(-2, 3)):
            mean = s0 + F(n, 4)
            if left == 0:
                if mean == 0:
                    rows.append((s0, F(n, 8)))
                continue
            price = F(n, 8) + mean**2 / (2 * left)
            if mean >= 0 and price <= H:
                rows.append((s0, price))
        text = "; ".join(f"spins {a}..{a + F(n, 2)} pay {p}" for a, p in rows)
        print(f"   N = {n}: level left {left}: {text}")


def part4():
    print("4. Same mechanism in D = 8, 6, 4 (n free inner planes, least number of waves)")
    for n in (1, 2, 3):
        m = 4 - n
        spin = [[F(i == j) for j in range(4)] for i in range(m)]
        waves = [
            [H * x for x in e] + [H] * n
            for e in product((1, -1), repeat=m)
            if e.count(-1) % 2 == 0
        ]
        assert all(dot(a, b) == (a == b) for a in waves for b in waves)
        vec = [[F(e * (i == j)) for j in range(4)] for i in range(4) for e in (1, -1)]
        spi = [
            [H * x for x in e] for e in product((1, -1), repeat=4) if e.count(-1) % 2
        ]
        out = Counter()
        for r in vec + spi:
            assert all(abs(dot(r, w)) == H for w in waves)
            price = project(r, spin + waves) / 2
            zero = F(len(waves), 8)
            assert project(r, waves) / 2 == zero
            kind = "spin 0" if not any(r[:m]) else "spin 1" if r in vec else "fermion"
            out[(kind, price)] += 1
        print(f"   D = {2 + 2 * m}: {len(waves)} complex S, zero modes cost {zero};")
        for (kind, price), k in sorted(out.items(), key=str):
            print(f"      {kind:8} price {price!s:>4}  states {k}")
    # D = 5: own spin SO(3) level 1 = SU(2) level 2; two complex S use level 1.
    print("   D = 5: 2 complex S, zero modes 1/4, spin level left 2 - 1 = 1:")
    print(f"      matter {F(4, 16)}, force {F(4, 16) + F(3, 4) / 3}; 1/(10-D) would be 1/5")


def part5():
    print("5. Interacting controls: Ramond ground charges of (k)^(k+2)")
    for n, name, dim in ((1, "torus (cubic)", 8), (2, "K3 (quartic)", 6), (3, "quintic", 4)):
        k = n
        one = [F(a + 1, k + 2) - H for a in range(k + 1)]
        tot = Counter(sum(c) for c in product(one, repeat=k + 2))
        keep = {q: c for q, c in sorted(tot.items()) if (q - F(n, 2)).denominator == 1}
        print(f"   {name}, D = {dim}: inner weight {F(n, 8)}")
        for q, c in keep.items():
            spin = F(4 - n, 8)
            print(f"      charge {q!s:>4}: {c:3} states, spin + charge = {spin + q * q / (2 * n)}")


def part6():
    print("6. Budget and energies per direction")
    print(f"   content 12 / 24 = {F(12, 24)}: the price 1/6 leaves 1/3 of the same 1/2")
    print(f"   per direction 1/24 + 1/48 = {F(1, 24) + F(1, 48)}, with or without the wave")
    print(f"   1/72 + 1/144 = {F(1, 72) + F(1, 144)} = 1/48, an identity of numbers")
    for d in (8, 6, 4):
        print(f"   D = {d}: 24 x 1/(10 - D) = {F(24, 10 - d)}")


if __name__ == "__main__":
    for part in (part1, part2, part3, part4, part5, part6):
        part()
