"""Right-current selection for the mixed A29 point, with momenta in sixths."""
from functools import lru_cache
from itertools import combinations_with_replacement, product

import numpy as np

SHIFT = (0, 1, 2, 3)
ROOTS = tuple(r for r in product((-1, 0, 1), repeat=4) if sum(x*x for x in r) == 2)


def current_roots(phase):
    """Right lattice insertion exp(-2 pi i delta.r) compensates H charge -1."""
    return tuple(r for r in ROOTS if (np.dot(SHIFT, r) + phase) % 6 == 0)


@lru_cache(maxsize=32)
def _sums(phase, count):
    """Unordered current assignments grouped by sum in root coordinates."""
    out = {}
    for roots in combinations_with_replacement(current_roots(phase), count):
        key = tuple(sum(r[i] for r in roots) for i in range(4))
        out.setdefault(key, []).append(roots)
    return out


class RightScreen:
    """D4 sums for massless terms after the ten charges and H momenta.

    A nonempty answer only passes a necessary test. All third-plane roots
    of the right phase are retained even if a coefficient might vanish.
    """

    def __init__(self, base, refined):
        index = {(*r[1], r[0], *r[2], *r[3:]): i for i, r in enumerate(base)}
        if len(index) != len(base):
            raise ValueError("ambiguous reference table")
        self.p = {}
        self.h = {}
        for k, q, h, en, n, p in refined:
            i = index[(*q, k, *h, en, n)]
            if i in self.p:
                raise ValueError("split multiplicity space")
            self.p[i] = np.array(p, dtype=int)
            self.h[i] = np.array(h, dtype=int) + 3

    def assignments(self, fields):
        """Pairs of first/third root multisets cancelling the exponential momenta."""
        h = sum(self.h[i] for i in fields)
        p = sum(self.p[i] for i in fields)
        if np.any(h % 6) or np.any(h < 6) or np.any(p % 6):
            return []
        a, b, c = h//6 - 1
        if a + b + c != len(fields) - 3:
            raise ValueError("unexpected total internal charge")
        third = _sums(-3, c)
        out = []
        for v, choices in _sums(1, a).items():
            target = tuple(-p//6 - v)
            out.extend(product(choices, third.get(target, ())))
        return out

    def surviving(self, support, terms):
        """Retain the external tuples and report their possible root assignments."""
        out = {}
        for legs, powers in terms.items():
            fields = [*legs, *np.repeat(support, powers)]
            if hits := self.assignments(fields):
                out[legs] = hits
        return out
