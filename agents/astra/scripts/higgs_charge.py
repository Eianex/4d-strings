"""Regular A4 chains. Fix one minimal momentum by the surviving Weyl group."""

from collections import Counter

import numpy as np
from agents.astra.scripts.unique_six import CENTRE, C, roots

FIRST = (0, 2, 0, 0, 0, 0, 0, 0)
SECOND = (1, 0, 0, 0, 0, 1, 0, 0)


def histogram(x):
    rs = np.array(sorted(roots()), dtype=int)
    gram = rs @ np.array(C, dtype=int) @ rs.T
    q = rs @ np.array(x)
    neutral = q == 0
    data = Counter()
    for i in range(len(rs)):
        b = np.flatnonzero(neutral & (gram[i] == -1))
        a = np.flatnonzero(neutral & (gram[i] == 0))
        for w in np.flatnonzero((q % 6 == 0) & (gram[i] == -1) & ((q == 0) | (q == 6))):
            aa = a[gram[w, a] == 0]
            bb = b[gram[w, b] == 0]
            n = int((gram[np.ix_(aa, bb)] == -1).sum())
            if n:
                data[int(q[w] // 6), int(q[i] + q[w] // 2), int(q[i] % 6)] += n
    return data


if __name__ == "__main__":
    for x in (CENTRE, FIRST, SECOND):
        print(x, sorted(histogram(x).items()))


def doublets(x, y):
    """Projections of a colour singlet of 6Y = +3 onto two A4 chains."""
    left, right = histogram(x), histogram(y)
    return {
        (d, a, r, e, b, s) for d, a, r in left for e, b, s in right if d + e == 1 and a + b == 3
    }
