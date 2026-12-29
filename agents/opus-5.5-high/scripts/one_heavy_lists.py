# ruff: noqa: E501, E741
r"""Input of sixth_lattices_orbits.cpp for the placements of N(A4^6) - A2 that low_ky2_a4.py left out: a hidden SU(4) (not SU(5)) in the second A4 and no whole SU(5) in any other A4  (task one-heavy-lowky, step 2)

The five A4 are equivalent in pairs (the automorphisms of the glue act twice transitively), so 'colour in the first, hidden group in the second' loses nothing.
N(A5^4 D4) - A2 without any condition on the hidden groups: the list a5_any of the task guarded-build (low_ky keeps SU(5) in the second A5); `minus A B` writes the rows of A that are not in B.
Run: python FILE OUT.txt   |  python FILE test LIST  |  python FILE minus A B OUT
"""
import sys

import numpy as np
from low_ky2_a4 import T4, WORDS, J, group, kinds

if __name__ == "__main__":
    if sys.argv[1] == "minus":
        b = set(open(sys.argv[3]))
        with open(sys.argv[4], "w") as f:
            f.writelines(l for l in open(sys.argv[2]) if l not in b)
        sys.exit()
    ka, kj, G = kinds("A4"), kinds("J4"), group()
    keep = lambda i, k: "D3" in ka[k] if i == 1 else "A4" not in ka[k]     # noqa: E731
    zero = [w for w, j in WORDS if j == 0]
    if sys.argv[1] == "test":
        have = {l.strip() for l in open(sys.argv[2])}
        rng, got, tot = np.random.default_rng(3), 0, 0
        while tot < 200:
            w = zero[rng.integers(len(zero))]
            a = [int(rng.choice([k for k, x in enumerate(T4[4]) if x[2] == w[i] and keep(i, k)])) for i in range(5)] + [int(rng.choice([k for k, x in enumerate(J[4]) if x[2] == w[5]]))]
            q = 3 * (sum(T4[4][k][1] @ T4[4][k][1] for k in a[:5]) + J[4][a[5]][1] @ J[4][a[5]][1])
            if "A2" not in ka[a[0]] or not (any("A1" in ka[k] for k in a[:5]) or "A1" in kj[a[5]]) or abs(q - round(q)) > 1e-6:
                continue
            tot += 1
            got += any(" ".join(str(int(m[i][a[p[i]]])) for i in range(6)) in have for p, m in G)
        print(got, tot)
        sys.exit()
    with open(sys.argv[1], "w") as f:
        print(6, file=f)
        print(0, 1, 5, 2, 3, 4, file=f)
        for i in range(6):
            lab, kd = (T4[4], ka) if i < 5 else (J[4], kj)
            print(len(lab), file=f)
            for k, x in enumerate(lab):
                print(x[2] if i == 5 or keep(i, k) else 99, x[1] @ x[1], int("A1" in kd[k]), file=f)
        c = [i for i, k in enumerate(ka) if "A2" in k]
        print(len(c), *c, file=f)
        print(len(zero), file=f)
        for x in zero:
            print(*x, file=f)
        print(len(G), file=f)
        for p, m in G:
            print(*p, file=f)
            for x in m:
                print(*x, file=f)
