# ruff: noqa: E501, E741
r"""D = 8, geometric even turns: E8 x E8 or SO(32) on T^2 / Z_(M/2), plane turned by phi = 2/M (half M = 4, third with h M = 6, quarter M = 8, sixth M = 12), shift V with g^(M/2) = (-1)^F e(P.(M/2)V)  (task origin-20).

At the fixed point 0 the sectors g^c, c = 1 .. M/2 - 1, know nothing of the size of the torus nor of Wilson lines.  A tachyon there is there for every torus and every line.
    E_L = -1 + P^2/2 + t(1-t)/2 + oscillators,   E_R = -1/2 + (r + c phi)^2/2 + t(1-t)/2 + oscillators,   P in L + cV, r in the vector class, t = c phi mod 1
    kept by g if  P.V - c V^2/2 + phi (n_t - n_(1-t))  =  (r + c phi).phi - c phi^2/2 + phi (m_t - m_(1-t))   mod 1.     (c = 1: the same as E_L - E_R integer: control)
Level matching: M (V^2 - phi^2) even.   List: every V of order M (Kac labels for E8, entries of V for SO(32)).
Run: python FILE 4 6 8 12
"""
import itertools
import sys
from collections import Counter, defaultdict

import numpy as np
from nosusy_z3_class import kac
from origin19_half import E8, R8, reduce


def right_levels(M, c):
    """{(E_R, phase)} of the right states below 0."""
    phi = 2 / M
    t = c * phi % 1
    out = set()
    for r in range(-3, 4):
        # r odd: the other planes empty; r even: one unit in another plane
        base = -.5 + (r + c * phi)**2 / 2 + t * (1 - t) / 2 + (0 if r % 2 else .5)
        for a, b in itertools.product(range(12), repeat=2):
            e = base + a * t + b * (1 - t)
            if e < -1e-9:
                out.add((round(e, 6), round(((r + c * phi) * phi - c * phi**2 / 2 + phi * (a - b)) % 1, 6) % 1))
    return out


def tachyons(states, M, c, V2):
    """Number of left states (norm, P.V mod 1): count that pair with a right tachyon and are kept; and the control of level matching for c = 1."""
    phi = 2 / M
    t, n = c * phi % 1, 0
    R = right_levels(M, c)
    for (p2, pv), k in states.items():
        for a, b in itertools.product(range(10), repeat=2):
            e = -1 + p2 / 2 + t * (1 - t) / 2 + a * t + b * (1 - t)
            if e > -1e-9:
                continue
            ph = pv - c * V2 / 2 + phi * (a - b)
            for er, pr in R:
                if abs(e - er) < 1e-5:
                    d = (ph - pr) % 1
                    keep = min(d, 1 - d) < 1e-5
                    if c == 1:
                        assert keep, "level matching"
                    n += k * keep
    return n


def e8_states(v, c, memo):
    k = (tuple(np.round(v, 6)), c)
    if k not in memo:
        x = E8 + shift_of(c * v)
        n = (x * x).sum(1)
        x, n = x[n < 1.9], n[n < 1.9]
        memo[k] = Counter(zip(np.round(n, 5).tolist(), (np.round(x @ v, 5) % 1).tolist(), strict=True))
    return memo[k]


def shift_of(s):
    return reduce(s)


def join(a, b, cap=1.9):
    out = defaultdict(int)
    for (n, p), k in a.items():
        for (m, q), l in b.items():
            if n + m < cap:
                out[round(n + m, 5), round(p + q, 5) % 1] += k * l
    return out


def scan_e8(M):
    K = [(reduce(v), l) for v, l in kac(R8, M)]
    memo, seen, left = {}, Counter(), []
    for (v, l), (w, m) in itertools.combinations_with_replacement(K, 2):
        x = M * (v @ v + w @ w - 4 / M**2) / 2
        if abs(x - round(x)) > 1e-6:
            continue
        seen["matched"] += 1
        for c in range(1, M // 2):
            if tachyons(join(e8_states(v, c, memo), e8_states(w, c, memo)), M, c, v @ v + w @ w):
                seen[f"tachyon first in g^{c}"] += 1
                break
        else:
            left.append((l, m))
    return len(K), dict(seen), left


def so32_states(num, half, M, c, V):
    """num[k] entries of V equal to k/M (+ 1/(2M) if half); vectors of D16+ + cV below norm 1.9 with phases, by one entry at a time."""
    out, U = defaultdict(int), 2 * M                                   # integers in units 1/U
    w = [round(U * x) for x in V]
    for spin in (0, M):
        cur = {(0, 0, 0): 1}
        for k, m in enumerate(num):
            opts = [(y * y, y * w[k], n % 2) for n in range(-9, 10) for y in [c * w[k] + spin + n * U] if y * y < 1.9 * U * U]
            for _ in range(m):
                new = defaultdict(int)
                for (a, b, p), z in cur.items():
                    for d, e, q in opts:
                        if a + d < 1.9 * U * U:
                            new[a + d, (b + e) % (U * U), (p + q) % 2] += z
                cur = new
        for (a, b, p), z in cur.items():
            if p == 0:
                out[a / U**2, b / U**2] += z
    return out


def scan_so32(M):
    """Entries k/M, or (k + 1/2)/M (then M V is in the spinor class); signs: one sign flip changes the class of the spinor, both are looked at through an entry 1 - v."""
    seen, left = Counter(), []
    for half in (0, 1):
        V = [(k + half / 2) / M for k in range(M // 2 + 1 - half)]
        V.append(1 - V[1 - half] if half else -V[1])                    # one entry with the other sign
        for num in itertools.product(range(17), repeat=len(V) - 2):
            for flip in (0, 1):
                rest = 16 - sum(num) - flip
                if rest < 0:
                    continue
                n = (*num, rest, flip)
                v2 = sum(a * x * x for a, x in zip(n, V, strict=True))
                x = M * (v2 - 4 / M**2) / 2
                tot = sum(a * round(M * x_ - half / 2) for a, x_ in zip(n, V, strict=True))
                if abs(x - round(x)) > 1e-6 or tot % 2:                 # M V in D16+ (sum of the integer parts even)
                    continue
                seen["matched"] += 1
                for c in range(1, M // 2):
                    if tachyons(so32_states(n, half, M, c, V), M, c, v2):
                        seen[f"tachyon first in g^{c}"] += 1
                        break
                else:
                    left.append((half, n))
    return dict(seen), left


if __name__ == "__main__":
    for M in [int(x) for x in sys.argv[1:]]:
        n, seen, left = scan_e8(M)
        print("M", M, "E8 x E8: shifts of one E8", n, seen, "| no tachyon at the fixed point:", len(left), left[:12], flush=True)
        if M <= 12:
            seen, left = scan_so32(M)
            print("M", M, "SO(32):", seen, "| no tachyon at the fixed point:", len(left), left[:12], flush=True)
