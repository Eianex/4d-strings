# ruff: noqa: E501, E731, E741
r"""How many massless fermions of one hand can share ALL left charges p?  (task origin-14)

k = (10 - D)/2 internal right planes.  General statement (proved in the report): at most 1, 1, 2, 4 for D = 10, 8, 6, 4; with supersymmetry at most k scalars.
planes(phi): copies from the right side alone when every plane turns by phi_i: internal spin fields s = (+-1/2)^k of each hand grouped by the phase s.phi mod 1, and the k directions grouped by phi_i.
letters(k): order 3 blocks.  Spin fields are sign vectors of 3k letters; two with the same p differ by a word of a linear ternary code with no word of weight 3 (a word of weight 3 is a free plane,
   which kills the hand).  Exhaustive search of the largest set of equal hand, and of the largest set of scalars (three letters each).
strings(): the same count on complete spectra (origin9 engine), D = 8, 6, 4, with and without supersymmetry.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""
import itertools
from collections import Counter

import numpy as np
from origin9_frozen import G_E6, cls_of, key, shifts
from origin9_gamma import basis, neighbour, spectrum


def planes(phi):
    """({hand: largest number of spin fields with one phase}, largest net number at one phase, largest number of planes with one turn, gravitino phase present)."""
    k = len(phi)
    c = {1: Counter(), -1: Counter()}
    for s in itertools.product((1, -1), repeat=k):
        c[int(np.prod(s)) if k else 1][round(sum(a * b for a, b in zip(s, phi, strict=True)) / 2 % 1, 6) % 1] += 1
    net = {x: c[1][x] - c[-1][x] for x in set(c[1]) | set(c[-1])}
    scal = Counter(round(p % 1, 6) % 1 for p in phi)
    return {h: max(v.values(), default=0) for h, v in c.items()}, max(map(abs, net.values())), max(scal.values(), default=0), bool(c[1][0] + c[-1][0])


def span_ok(code, w):
    """Add the word w to a code (set of tuples mod 3); None if a word of weight 1..5 or not 0 mod 3 appears."""
    if tuple(w % 3) in code:
        return code
    a = np.array(sorted(code))
    new = np.vstack([a, (a + w) % 3, (a - w) % 3])
    t = (new != 0).sum(1)
    if ((t > 0) & ((t < 6) | (t % 3 != 0))).any():
        return None
    return frozenset(map(tuple, new.tolist()))


def largest(cands, zero):
    """Largest set containing cands[0] whose differences span an allowed code (depth first, exhaustive)."""
    best = []

    def rec(chosen, code, rest):
        nonlocal best
        if len(chosen) > len(best):
            best = list(chosen)
        for n, i in enumerate(rest):
            if len(chosen) + len(rest) - n <= len(best):
                return
            c = span_ok(code, cands[i] - cands[0])
            if c is not None:
                rec([*chosen, i], c, rest[n + 1:])

    rec([0], frozenset([zero]), list(range(1, len(cands))))
    return best


def letters(k):
    n = 3 * k
    zero = (0,) * n
    s = np.array([x for x in itertools.product((1, -1), repeat=n) if np.prod(x) == 1])      # difference = 2 x (flipped letters) = - word of +-1
    s = s[np.lexsort(-s.T[::-1])]
    s = np.vstack([np.ones((1, n), int), s[(s != 1).any(1)]])
    s = s[[i == 0 or (x != 1).sum() % 3 == 0 and (x != 1).sum() >= 6 for i, x in enumerate(s)]]
    f = largest(s, zero)
    t = [np.r_[np.ones(3, int), np.zeros(n - 3, int)]]
    for a in itertools.combinations(range(n), 3):
        for sg in itertools.product((1, -1), repeat=3):
            x = np.zeros(n, int)
            x[list(a)] = sg
            t.append(x)
    t = np.array([t[0]] + [x for x in t[1:] if ((x - t[0]) % 3 != 0).any()])
    b = largest(t, zero)
    return s[f], t[b]


def copies(s, sig, nl):
    """Fermions of a full spectrum: largest number of equal p within one hand, largest net number at one p, largest number of scalars with equal p.
    Hand of an internal fermion: parity of the norm of the difference with a reference one."""
    fe = s["fe"]
    hand = np.round(((fe - fe[0]) ** 2) @ sig).astype(int) % 2
    c = [Counter(key(x) for x in fe[hand == h][:, :nl]) for h in (0, 1)]
    net = max(abs(c[0][p] - c[1][p]) for p in set(c[0]) | set(c[1]))
    sc = Counter(key(x) for x in s["sc"][:, :nl])
    return max(max(x.values()) for x in c), net, max(sc.values(), default=0)


T3 = 1 / 3
KINDS = {"D = 8, one turn": (1, [(4 * T3,)]), "D = 6, equal turns": (2, [(T3, -T3)]), "D = 4, three equal turns": (3, [(T3, T3, -2 * T3)]), "D = 4, two equal, one free": (3, [(T3, -T3, 0)]),
         "D = 4, two independent turns": (3, [(T3, 0, -T3), (0, T3, -T3)]), "D = 4, three independent, no susy": (3, [(4 * T3, 0, 0), (0, 4 * T3, 0), (0, 0, 4 * T3)])}


def strings(each=3, steps=2, seed=1):
    rng = np.random.default_rng(seed)
    v = [x for x in shifts("E6", 3) if cls_of("E6", 3 * x) == 0]
    w = [x for x in shifts("A2", 3) if cls_of("A2", 3 * x) == 0]
    out = {}
    for name, (k, phis) in KINDS.items():
        left = ["E6"] * 3 + ["A2"] * (k - 1)
        glue = [((*a, *x), (*b, *x)) for a, b in G_E6 for x in itertools.product(range(3), repeat=k - 1)]
        rows, n = Counter(), 0
        while n < each:
            try:
                b, sig, nl = basis(left, k, glue, [([v[rng.integers(len(v))] for _ in range(3)] + [w[rng.integers(len(w))] for _ in range(k - 1)], p, 3) for p in phis])
            except (ValueError, AssertionError):
                continue
            n += 1
            for _ in range(steps):
                s = spectrum(b, sig, nl)
                if len(s["fe"]):
                    rows[(*copies(s, sig, nl), len(s["ino"]) > 0)] += 1
                b = neighbour(b, sig, nl, rng)
        out[name] = dict(rows)
    return out


if __name__ == "__main__":
    H, S = 1 / 2, 1 / 6
    print("right side alone: phi, copies by hand, net, equal planes, supersymmetry")
    for p in [(), (T3,), (4 * T3,), (H, H), (T3, -T3), (T3, T3, -2 * T3), (4 * T3, 0, 0), (H, H, H), (S, S, S), (1 / 4, 1 / 4, -H), (S, S, -T3), (S, T3, -H), (H, -H, 0), (H, H, H, H), (1 / 4,) * 3 + (-3 / 4,)]:
        print(" D =", 10 - 2 * len(p), np.round(p, 3).tolist(), planes(p))
    for k in (1, 2, 3):
        f, b = letters(k)
        print("letters, D =", 10 - 2 * k, "fermions of one hand:", len(f), "scalars:", len(b))
        print(f, "\n", b)
    for n, r in strings().items():
        print(n, "{(one hand, net, scalars, susy): strings}", r)
