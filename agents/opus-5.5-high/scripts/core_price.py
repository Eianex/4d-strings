# ruff: noqa: E501, E741
"""core-price: second reading of string B of core-noplanes (written without its program) and the flow test on M50.

String B is summed as a path integral over commuting pairs (a, b) of motions of T^6. Every commuting pair of spinor lifts lies in
one torus of Spin(6), so its fermions are theta sums with shifts (v, w); left (E8 x E8, standard inclusion) and right use the SAME (v, w).
Run: PYTHONPATH=agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/core_price.py
"""
from fractions import Fraction as F
from itertools import product

import numpy as np

PI = np.pi
N = np.arange(-9, 10)

# ---------- fermion blocks ----------


def th(al, be, v, w, z, tau):
    """sum over n + al/2 + v of q^(p^2/2) exp(2 pi i (p - v/2) w + 2 pi i p z), with the sign exp(i pi be n)."""
    p = N + al / 2 + v
    return np.sum(np.exp(1j * PI * tau * p * p + 2j * PI * (p - v / 2) * w + 2j * PI * p * z + 1j * PI * be * N))


def e8(v, w, tau, z=None):
    v, w, z = (np.pad(np.array(x, float), (0, 8 - len(x))) for x in (v, w, z if z is not None else [0]))
    return sum(np.prod([th(a, b, *t, tau) for t in zip(v, w, z, strict=True)]) for a in (0, 1) for b in (0, 1)) / 2


def right(v, w, tau, zJ=0, zs=0):
    """bosons minus fermions of the spin side, light cone: vector minus spinor of SO(8), as a function of tau (conjugate it outside)."""
    v, w, z = np.array([0, *v], float), np.array([0, *w], float), np.array([zs, zJ, zJ, zJ], complex)
    s = lambda a, b: np.prod([th(a, b, *t, tau) for t in zip(v, w, z, strict=True)])   # noqa: E731
    return (s(0, 0) - s(0, 1)) / 2 - (s(1, 0) + s(1, 1)) / 2


def eta(tau):
    return np.exp(2j * PI * tau / 24) * np.prod(1 - np.exp(2j * PI * tau * np.arange(1, 60)))


def t234(tau):
    n, h = np.arange(-12, 13), np.arange(-12, 12) + .5
    return np.sum(np.exp(1j * PI * tau * h * h)), np.sum(np.exp(1j * PI * tau * n * n)), np.sum((-1.) ** n * np.exp(1j * PI * tau * n * n))


# ---------- string B ----------
S1, S2 = np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]])
S3, ID = np.diag([1, -1]).astype(complex), np.eye(2)
k3 = lambda a, b, c: np.kron(np.kron(a, b), c)   # noqa: E731
GAM = [k3(S1, ID, ID), k3(S2, ID, ID), k3(S3, S1, ID), k3(S3, S2, ID), k3(S3, S3, S1), k3(S3, S3, S2)]
h = F(1, 2)
GEN = [((-1, -1, -1, -1, 1, 1), (0,) * 6), ((1, 1, -1, -1, -1, -1), (0,) * 6),
       ((1, -1, 1, -1, 1, 1), (h, h, 0, 0, h, 0)), ((1, 1, 1, -1, 1, -1), (0, 0, h, h, h, 0))]


def lift(R):
    U = np.eye(8, dtype=complex)
    for i in range(6):
        if R[i] < 0:
            U = U @ GAM[i]
    return U


def times(g, k):
    return tuple(a * b for a, b in zip(g[0], k[0], strict=True)), tuple(s + r * t for r, s, t in zip(g[0], g[1], k[1], strict=True)), g[2] @ k[2]


def loop_sign(t):
    return -1 if (t[3] + t[4]) % 2 else 1


def reduced(g):
    """same motion with shifts in [0, 1): the lattice loop taken out carries the spinor sign."""
    s = tuple(x % 1 for x in g[1])
    return g[0], s, g[2] * loop_sign([x - y for x, y in zip(g[1], s, strict=True)])


def point_group():
    gens = [(R, tuple(map(F, s)), lift(R)) for R, s in GEN]
    seen = {(1,) * 6: ((1,) * 6, (F(0),) * 6, np.eye(8, dtype=complex))}
    todo, clash = list(seen.values()), 0
    while todo:
        g = todo.pop()
        for k in gens:
            x = reduced(times(k, g))
            if x[0] in seen:
                y = seen[x[0]]
                clash += not (y[1] == x[1] and np.allclose(y[2], x[2]))
            else:
                seen[x[0]] = x
                todo.append(x)
    for g in seen.values():                                             # every product, not only the ones met on the way
        for k in seen.values():
            x = reduced(times(g, k))
            clash += not (seen[x[0]][1] == x[1] and np.allclose(seen[x[0]][2], x[2]))
    return seen, clash


def even(order):
    return sum(order[i] > order[j] for i in range(6) for j in range(i + 1, 6)) % 2 == 0


def torus_element(v, fr):
    U = np.eye(8, dtype=complex)
    for x, (i, j) in zip(v, fr, strict=True):
        U = U @ (np.cos(PI * x) * np.eye(8) + np.sin(PI * x) * GAM[i] @ GAM[j])
    return U


def torus(a, b):
    """positively oriented frame of three planes where both lifts are turns; None if the pair has none (then the lifts do not commute)."""
    cl = {}
    for i in range(6):
        cl.setdefault((a[0][i], b[0][i]), []).append(i)
    if any(len(x) % 2 for x in cl.values()):
        return None
    fr = [tuple(x[i:i + 2]) for x in cl.values() for i in range(0, len(x), 2)]
    if not even([i for p in fr for i in p]):
        fr[0] = fr[0][::-1]
    out = []
    for g in (a, b):
        v = [0. if g[0][i] > 0 else .5 for i, _ in fr]
        U = torus_element(v, fr)
        if np.allclose(U, -g[2]):
            v[0] += 1
        assert np.allclose(torus_element(v, fr), g[2])
        out.append(tuple(v))
    return out


PG, CLASH = point_group()


def circle(ea, eb, sa, sb, tau, r2):
    """one direction x ~ x + 2 (two loops): path integral with x -> ea x + sa, eb x + sb; r2 = radius^2 / alpha'."""
    t2, e = tau.imag, eta(tau)
    if ea == eb == 1:
        m, n = np.meshgrid(2 * np.arange(-8, 9) + float(sa), 2 * np.arange(-8, 9) + float(sb))
        return 2 * np.sqrt(r2 / t2) / abs(e) ** 2 * np.sum(np.exp(-PI * r2 * abs(m * tau + n) ** 2 / t2))
    fix = [k for k in range(8) if (F(k, 4) * (ea - 1) + sa) % 2 == 0 and (F(k, 4) * (eb - 1) + sb) % 2 == 0]
    if not fix:
        return 0.
    t2_, t3_, t4_ = t234(tau)
    return len(fix) * abs(e / {(1, -1): t2_, (-1, 1): t4_, (-1, -1): t3_}[(ea, eb)])


def pairs(tau, r2):
    """for each pair of point elements and pair of spinor signs, the sum of the six directions over the loops."""
    for a, b in product(PG.values(), repeat=2):
        tab = {(0, 0): 1.}
        for i in range(6):
            new = {}
            for la, lb in product((0, 1), repeat=2):
                c = circle(a[0][i], b[0][i], a[1][i] + la, b[1][i] + lb, tau, r2[i])
                if c:
                    f = (la, lb) if i in (3, 4) else (0, 0)
                    for x, y in tab.items():
                        key = ((x[0] + f[0]) % 2, (x[1] + f[1]) % 2)
                        new[key] = new.get(key, 0) + y * c
            tab = new
        for (sa, sb), c in tab.items():
            yield (a[0], a[1], a[2] * (-1) ** sa), (b[0], b[1], b[2] * (-1) ** sb), c


def z_b(tau, r2):
    """whole one-loop integrand of B, invariant measure left out."""
    tot, e, bad, cache = 0, eta(tau), 0, {}
    for a, b, c in pairs(tau, r2):
        t = torus(a, b)
        if t is None:
            bad += 1
            continue
        if tuple(t) not in cache:
            cache[tuple(t)] = e8(*t, tau) * np.conj(right(*t, tau))
        tot += c * cache[tuple(t)]
    return tot / 1024 * e8([0], [0], tau) / e ** 16 / np.conj(e) ** 4 / (tau.imag * abs(e) ** 4), bad


def index_16():
    """net number of 16: right side reduced to its zero modes; coefficient q^0 of charge 5/2 of the U(1) that adds the five weights of SO(10)."""
    n1, n2, t2 = 12, 12, .75
    acc = 0
    for i in range(n1):
        tau = i / n1 + 1j * t2
        e = eta(tau)
        for a, b, c in pairs(tau, [1.] * 6):
            t = torus(a, b)
            if t is None or any(x == y == 1 for x, y in zip(a[0], b[0], strict=True)):
                continue                                                # a still common direction: fermion zero mode, contributes nothing
            v, w = t
            r = np.prod([sum(1j ** (2 * k - 1) * np.exp(1j * PI * tau * (k - .5 + x) ** 2 + 2j * PI * (k - .5 + x / 2) * y) for k in range(-9, 10)) for x, y in zip(v, w, strict=True)])
            for j in range(n2):
                z = j / n2
                g = e8_so10(v, w, z, tau)
                acc += c * np.conj(r / e ** 3) * g * np.exp(-2j * PI * z * 2.5) / e ** 18 * e8([0], [0], tau)
    return acc / 1024 / n1 / n2


def e8_so10(v, w, z, tau, memo={}):   # noqa: B006
    k = (v, w, round(z, 6), tau)
    if k not in memo:
        memo[k] = e8([*v, 0, 0, 0, 0, 0], [*w, 0, 0, 0, 0, 0], tau, [0, 0, 0] + [z] * 5)
    return memo[k]


# ---------- tachyons of B ----------


def tachyons():
    """per kind of motion: lowest left and right energy, least (loops)^2 in the still directions, radius^2/alpha' that lifts it."""
    vec = [x for x in product((-1, 0, 1), repeat=4) if sum(map(abs, x)) == 1]
    spi = [x for x in product((-h, h), repeat=4) if sum(x) % 2 == 0]
    roots = [tuple(x) for x in product((-1, 0, 1), repeat=8) if sum(map(abs, x)) == 2] + [(0,) * 8] + [tuple(2 * e if i == j else 0 for i in range(8)) for j in range(8) for e in (-1, 1)] + [x for x in product((-h, h), repeat=8) if sum(x) % 2 == 0]
    out = {}
    for R, s, U in PG.values():
        n = sum(x < 0 for x in R)
        for l in product((0, 1), repeat=6):
            fr = torus((R, s, U * loop_sign(l)), PG[(1,) * 6])[0]
            v = [F(x).limit_denominator(4) for x in fr]
            er = F(-1, 2) + F(n, 16) + min(sum((r + x) ** 2 for r, x in zip(p, [0, *v], strict=True)) for p in vec + spi) / 2
            el = -1 + F(n, 16) + min(sum((r + x) ** 2 for r, x in zip(p, [*v] + [0] * 5, strict=True)) for p in roots) / 2
            w2 = sum(min(((x + k + 2 * m) ** 2) for m in (-2, -1, 0, 1)) for x, k, e in zip(s, l, R, strict=True) if e > 0)
            key = (n, tuple(sorted(abs(x) % 2 for x in v)) if n == 0 else "", el, er)
            out[key] = min(out.get(key, 99), w2)
    return out


# ---------- the flow, on M50 ----------


def z_m50(tau, zJ, zs):
    """M50 with fugacities of the common charge q and of the outer spin s."""
    e, tot, t2 = eta(tau), 0, tau.imag
    th3 = (1 / 3, 1 / 3, -2 / 3)
    m = np.arange(-6, 7)
    a, b, c, d = np.meshgrid(m, m, m, m)
    lam = np.exp(2j * PI / 3)
    still = 1.3 / t2 * np.sum(np.exp(-PI * 1.5 * abs((a + b * lam) * tau + c + d * lam) ** 2 / t2)) / abs(e) ** 4   # its size plays no part in the flow
    for A, B in product(range(6), repeat=2):
        v, w = ([A * x for x in th3], [B * x for x in th3])
        v[0], w[0] = v[0] + A, w[0] + B
        bos = still ** 3
        if A % 3 or B % 3:
            p = A / 3 % 1
            t1 = lambda x, y: sum(1j ** (2 * k - 1) * np.exp(1j * PI * tau * (k - .5 + x) ** 2 + 2j * PI * (k - .5 + x) * y) for k in range(-9, 10))   # noqa: B023, E731
            bos = 27 * abs(e / t1(p, B / 3 % 1)) ** 6
        tot += bos * e8(v, w, tau) ** 2 * np.conj(right(v, w, tau, np.conj(zJ), np.conj(zs)))
    return tot / 6 / e ** 16 / np.conj(e) ** 4 / (t2 * abs(e) ** 4)


def rel(x, y):
    return abs(x - y) / max(abs(x), abs(y))


def flow_test():
    """z are the angles seen by the right side: the right function is conj(right(tau, conj z)), charge factor exp(-2 pi i q conj...)."""
    tau, zJ, zs = .13 + .93j, .21 + .05j, -.12 + .08j
    Z = lambda x, y: z_m50(tau, x, y)   # noqa: E731
    z0 = Z(zJ, zs)
    print("  periods: (1, -1)", f"{rel(Z(zJ + 1, zs - 1), z0):.0e}", " (1, 1)", f"{rel(Z(zJ + 1, zs + 1), z0):.0e}", " (1, 0) must fail:", f"{rel(Z(zJ + 1, zs), z0):.1f}")
    tb = np.conj(tau)
    for s in (-1, 1):
        # right(tau, z + tau n) = exp(-i pi n.n tau - 2 pi i n.z) right(tau, z); level 3 for J and 1 for s: n.n = 4
        f = np.conj(np.exp(-1j * PI * 4 * tau - 2j * PI * (3 * np.conj(zJ) + s * np.conj(zs))))
        print(f"  flow (dq, ds) = (3, {s:+d}):", f"{rel(Z(zJ + tb, zs + s * tb), f * z0):.0e}")
    kept = (Z(0, 0) - Z(.5, .5)) / 2                                    # states with q + s odd, the half that holds the graviton
    half = lambda x: Z(x + tb / 2, x + tb / 2) * np.conj(np.exp(1j * PI * tau))   # noqa: E731    (dq, ds) = (3/2, 1/2), weight + (q + s + 1)/2
    made = (half(0) - half(.5)) / 2                                     # the same states after half a flow: bosons and fermions swapped
    print(f"  M50, bosons - fermions: all {Z(0, 0).real:.4f}; kept half {kept.real:.4f}; made half {-made.real:.4f}; kept + made {abs(kept - made):.0e}")


def main():
    print("PART 1. string B, second reading")
    print("  point group", len(PG), "; clashes of shift or spinor sign in all 256 products:", CLASH)
    ch = sum(abs(np.trace(U)) ** 2 for _, _, U in PG.values()) / len(PG)
    cg = [np.trace(U @ np.diag(np.where(np.diag(np.linalg.multi_dot(GAM)).imag > 0, 1, 0))) for _, _, U in PG.values()]
    print("  norm of the 8 inner spinors", round(ch, 6), "; of the 4 of one hand", round(sum(abs(x) ** 2 for x in cg) / 16, 6))
    print("  kept 2-forms", sum(all(R[i] == R[j] for R in PG) for i in range(6) for j in range(i)), "; kept 1-forms", sum(all(R[i] > 0 for R in PG) for i in range(6)))
    z2 = {R for R in PG if all(x == 0 for x in PG[R][1])}
    free = [R for R in PG if R not in z2 and any(e > 0 and s % 1 for e, s in zip(R, PG[R][1], strict=True))]
    print("  elements without shift", len(z2), "; the others", 16 - len(z2), ", with a half step in a still direction", len(free))
    r2 = [16., 17., 18.5, 16.2, 19., 17.7]
    r2 = [x / 12 for x in r2]                                           # small radii make the check harder; invariance holds at any size
    for tau in (.13 + .93j, -.31 + 1.12j):
        z, bad = z_b(tau, r2)
        print(f"  tau {tau}: Z = {z:.6g}; error under S {rel(z_b(-1 / tau, r2)[0], z):.0e}, under T {rel(z_b(tau + 1, r2)[0], z):.0e}; pairs that close as motions but not on spinors: {bad}")
    print("  net 16 of SO(10), up to the unit i^3 of three zero modes:", np.round(index_16() / 1j, 6))
    print("  sectors (turned directions, -, left start, right start): least loops^2 -> size^2/alpha' that lifts the start")
    for k, w in sorted(tachyons().items(), key=str):
        print("   ", k[0], *map(str, k[2:]), "| loops^2", w, "|", "no need" if k[3] >= 0 else f"size^2 >= {-2 * (k[2] + k[3]) / w} from the sum of both sides" if w else "NONE")
    print("PART 2. the flow on M50 (common charge whole on bosons)")
    flow_test()
    print("PART 3. what a loop does to the half-spin operator exp(i pi (r.v)) of each string")
    spin = [x for x in product((1, -1), repeat=3)]
    for name, v in (("third of a turn, no sign", (F(1, 3), F(1, 3), F(-2, 3))), ("M50: third and sign", (F(4, 3), F(1, 3), F(-2, 3))), ("R9591: half turn of three planes", (h, h, h))):
        ph = sorted({(sum(a * b for a, b in zip(s, v, strict=True)) / 2) % 1 for s in spin})
        print("  ", name, "| phases in turns:", *map(str, ph), "| best:", min(ph, key=lambda x: (2 * x) % 1 != 0))
    print("   B: the four operators of one hand mix; commuting lifts?", all(np.allclose(a[2] @ b[2], b[2] @ a[2]) for a in PG.values() for b in PG.values()))


if __name__ == "__main__":
    main()
