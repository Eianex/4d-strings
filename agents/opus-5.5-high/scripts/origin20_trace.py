# ruff: noqa: E501, E741
r"""Sum of the masses^2 of the 32 scalars J psi (Laplacian of the one-loop energy) over the tachyon-free region of the D = 8 half-turn strings: is it ever positive?  (task origin-20)

Lap V = sum of psi_(w^2)(w_R^2), again one function of one variable; `descend` of origin20_minima.py on -Lap V finds its largest values inside the region w_R^2 >= 1.
Run: python FILE check | FILE all|seven|three first last
"""
import sys
import time

import numpy as np
from origin20_energy import MASS, Psi
from origin20_minima import descend, describe, seven, three, whole

if __name__ == "__main__":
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
