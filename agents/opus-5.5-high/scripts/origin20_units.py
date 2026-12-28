# ruff: noqa: E501, E741
r"""D = 8, any turn with (-1)^F in the group: how many purely left unit vectors (tachyons without momentum, to be removed by the turn) leave room for the others?  (task origin-20)

At any point the k orthogonal unit vectors split off: L = Z^k + K, K unimodular of signature (18 - k, 2), odd (or even: k = 8, 16) without purely left unit vectors.
If k >= 1 every state with right momentum needs w_R^2 >= 1 for w^2 = 1 and for w null (lambda + w): states with w_R != 0 cannot be removed by a turn of the right plane (its powers move them freely).
Largest least w_R^2 over all planes P, by the linear programs of origin20_room.py.   Run: python FILE [k ...]
"""
import sys

import numpy as np
from origin20_room import H, Space, block, e8_gram, root_system


def space(k, even=False):
    n = 16 - k                                                         # signature (n + 2, 2)
    e = [H, H] + ([e8_gram()] if n >= 8 else []) + ([e8_gram()] if n == 16 else [])
    m = n - (8 if n >= 8 else 0) - (8 if n == 16 else 0)
    if even or n == 16 or n == 8 and even:
        assert m == 0
        return Space(block(*e))
    if m == 0:                                                         # odd: H + <1> + <-1>
        e[0] = np.diag([1, -1])
        return Space(block(*e))
    return Space(block(np.eye(m), *e))


if __name__ == "__main__":
    ks = [int(x) for x in sys.argv[1:]] or list(range(1, 17))
    for k in ks:
        for even in ((False, True) if k in (8, 16) else (False,)):
            S = space(k, even)
            assert abs(abs(np.linalg.det(S.g)) - 1) < 1e-6
            res = []
            for seed in range(6):
                N, b = S.climb(S.start(np.random.default_rng(seed)), cap=2.4)
                res.append((b, N))
            res.sort(key=lambda x: -x[0])
            print("k", k, "even" if even else "odd", "least w_R^2 at the best planes", [round(b, 4) for b, _ in res], "roots", root_system(S, res[0][1])[1], flush=True)
