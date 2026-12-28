# ruff: noqa: E501, E741
r"""Sum of the masses^2 of the 32 scalars J psi (Laplacian of the one-loop energy) over the tachyon-free region of the D = 8 half-turn strings: is it ever positive?  (task origin-20)

Lap V = sum of psi_(w^2)(w_R^2), again one function of one variable; `descend` of origin20_minima.py on -Lap V finds its largest values inside the region w_R^2 >= 1.
Run: python FILE check | FILE all|seven|three first last | FILE slide 14 all
"""
import glob
import sys
import time

import numpy as np
from origin20_energy import MASS, Psi
from origin20_minima import descend, describe, seven, three, whole
from scipy.optimize import linprog


def slide(S, N, steps=40, h=.1, cut=4.5):
    """Goes on along the edge: linear programs that lower S.value and keep w_R^2 >= 1."""
    v = S.value(N, 0, cut)[0]
    for _ in range(steps):
        E = S.left(N)
        s = S.value(N, 1, cut, E)[1]
        w, n, r = S.vectors(N, 1.6)
        k = (n == 1) | (n == 0)
        r, l = r[k], w[k] @ S.g @ E.T
        D = 2 * np.einsum("ai,aj->aij", r, l).reshape(len(l), -1)
        f = (r * r).sum(1)
        while h > 1e-4:
            x = linprog(s, A_ub=-D, b_ub=f - 1, bounds=[(-h, h)] * len(s), method="highs").x
            x = None if x is None else x.reshape(2, -1)
            if x is not None:
                M = S.ortho(S.move(N, x, E))
                if S.room(M, 1.2) < 1:                                 # back inside
                    M, b = S.climb(M, steps=6, cap=1.0005)
                if S.room(M, 1.2) >= 1 - 1e-6:
                    u = S.value(M, 0, cut)[0]
                    if u < v - 1e-2:
                        break
            h /= 2
        else:
            break
        N, v, h = M, u, min(.15, 1.5 * h)
    return N, v


if __name__ == "__main__" and sys.argv[1] == "slide":                   # from the stored ends of the runs, best first
    S = seven() if sys.argv[3] == "seven" else whole()
    res = []
    S.cls, S.sign = Psi, -1
    for f in sorted(glob.glob(f"/tmp/origin-20/trace_{sys.argv[3]}*.npy")):
        N = np.load(f)
        res.append((S.value(N, 0, 4.5)[0], f, N))
    res.sort(key=lambda x: x[0])
    for v0, f, N in res[:int(sys.argv[2])]:
        t = time.time()
        N, v = slide(S, N, steps=200)
        np.save(f.replace("trace_", "slide_"), N)
        c = -S.value(N, 0, 5.5)[0] * MASS
        S.cls, S.sign = type(S).cls, 1
        print(f.split("/")[-1], "from", round(-v0 * MASS, 1), "to", round(-v * MASS, 1), "(cut 5.5:", round(c, 1), ")", describe(S, N), f"{time.time() - t:.0f} s", flush=True)
        S.cls, S.sign = Psi, -1
elif __name__ == "__main__":
    kind = sys.argv[1]
    if kind == "check":
        S = whole()
        N, b = S.climb(S.start(np.random.default_rng(1)), cap=1.06)
        for cut in (4.5, 5., 5.5):
            S.cls = type(S).cls
            E = S.left(N)
            v, s, h = S.value(N, cut=cut)
            S.cls = Psi
            v2, s2, h2 = S.value(N, cut=cut, E=E)
            X = np.zeros((2, len(E)))
            X[0, 3], X[1, 5], e = .6, .8, 1e-3
            num = (S.value(S.move(N, e * X, E), 0, cut)[0] - S.value(S.move(N, -e * X, E), 0, cut)[0]) / 2 / e
            print("room", b, "cut", cut, "V", v, "trace", np.trace(h) * MASS, "Laplacian", v2 * MASS, "slope of it", num, -s2.reshape(2, -1)[0, 3] * .6 - s2.reshape(2, -1)[1, 5] * .8, flush=True)
        sys.exit()
    S = {"seven": seven, "three": three, "all": whole}[kind]()
    for seed in range(int(sys.argv[2]), int(sys.argv[3])):
        t, rng = time.time(), np.random.default_rng(seed)
        for _ in range(20):
            N, b = S.climb(S.start(rng), cap=1.06)
            if b > 1.03:
                break
        else:
            continue
        S.cls, S.sign = Psi, -1
        v0 = -S.value(N, 0, 4.5)[0] * MASS
        a = describe(S, N)
        N, how, v, sl, w = descend(S, N, log=len(sys.argv) > 4)
        v5 = -S.value(N, 0, 5.5)[0] * MASS
        S.cls, S.sign = type(S).cls, 1
        print(kind, seed, "start", a, "sum of masses", round(v0, 1), "\n    ->", how, "largest sum", round(-v * MASS, 1), "(cut 5.5:", round(v5, 1), ") V_h", round(S.value(N, 0, 5.)[0], 1), describe(S, N), f"{time.time() - t:.0f} s", flush=True)
        np.save(f"/tmp/origin-20/trace_{kind}{seed}.npy", N)
