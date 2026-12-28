# ruff: noqa: E501, E731, E741
r"""Is a flat ray safe?  Cubic couplings among massless scalars (task origin-11, step 2).

phi1 phi2 phi3 without derivatives needs p1 + p2 + p3 = 0 and R1 + R2 + R3 = +- sqrt3 e_a (one supercurrent acts), e_a a letter.
If phi1 is switched on, phi2 and phi3 mix at first order and one of the two combinations gets a negative mass squared: a tachyon, however small phi1 is.
"""
import sys

import numpy as np
from origin9_gamma import classes, neighbour, spectrum
from origin9_mixed import axes, load
from origin10_roads import four_cycles

PRIMES = np.sqrt([2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139.0])


def cubic_list(s, nl, k):
    """Triples of scalars of the list s with a cubic coupling."""
    ax = axes(classes(s, nl), k) * np.sqrt(3)
    code = lambda x: np.round(x @ PRIMES[:x.shape[-1]], 3)
    h = code(s)
    o = np.argsort(h)
    g = np.round(3 * s[:, :nl] @ s[:, :nl].T).astype(int)
    I, J = np.nonzero(np.triu(g == -3))
    out = set()
    for a in ax:
        for q in (1, -1):
            w = -s[I] - s[J]
            w[:, nl:] += q * a
            near = np.abs((w[:, nl:] ** 2).sum(1) - 1) < 1e-4
            ii, jj, w = I[near], J[near], w[near]
            pos = np.searchsorted(h[o], code(w) - 2e-3)
            for i, j, x, p in zip(ii, jj, w, pos, strict=True):
                while p < len(o) and h[o[p]] < code(x) + 2e-3:
                    if np.abs(s[o[p]] - x).max() < 1e-4:
                        out.add(tuple(sorted((int(i), int(j), int(o[p])))))
                    p += 1
    return out


def cubics(name):
    b, sig, nl = load(name)
    s = spectrum(b, sig, nl, False)["sc"]
    t = cubic_list(s, nl, 3)
    n = np.zeros(len(s), int)
    for x in t:
        n[list(x)] += 1
    rays = four_cycles(name)[2]
    return dict(scalars=len(s), cubic=len(t), scalars_in_some=int((n > 0).sum()), cubics_of_ray_fields=[[int(n[i]) for i in c] for c in rays[:4]])


def walk(kind, seed, seconds):
    """Counterexample search: a string without supersymmetry, without tachyons and without cubic couplings.  Random neighbours; every printed number is an exact count."""
    import time

    from origin9_walk import KIND, start

    f = 4 / 3
    KIND.update({"6b": (2, [(f, 0), (0, f)]), "2b": (4, [tuple(f * (i == j) for i in range(4)) for j in range(4)])})
    rng, k = np.random.default_rng(seed), KIND[kind][0]
    b, sig, nl = start(kind, rng)
    t0, cur, best, n, free = time.time(), 1e9, 1e9, 0, []
    while time.time() - t0 < seconds:
        c = neighbour(b, sig, nl, rng)
        s = spectrum(c, sig, nl, False)
        n, t = n + 1, len(s["tach"])
        m = len(cubic_list(s["sc"], nl, k)) if t < 13 and len(s["sc"]) else 10**4
        e = t / 6 + min(m, 2000) / 150
        if t == 0:
            free.append(m)
        if e <= cur or rng.random() < np.exp((cur - e) / 0.7):
            b, cur = c, e
        if e < best:
            best = e
            print(round(time.time() - t0), n, "tachyons", t, "cubic", m, "roots", len(s["roots"]), "scalars", len(s["sc"]), flush=True)
            if t == 0:
                np.save(f"/tmp/origin-11/best_{kind}_{seed}.npy", c)
            if t == 0 and m == 0:
                break
    print("sampled", n, "without tachyon", len(free), "cubic couplings in those:", sorted(free)[:12])


if __name__ == "__main__":
    if len(sys.argv) > 1:
        walk(sys.argv[1], int(sys.argv[2]), float(sys.argv[3]))
    else:
        for x in ("D4_closed_a", "D4_nosusy_closed", "D4_closed_quarks"):
            print(x, cubics(x), flush=True)
