"""Free NS oscillator test in twelfths, four angles in sixths."""

from fractions import Fraction as F
from itertools import combinations_with_replacement


def balances(turns):
    # Positive oscillator energies only. Exact zero modes do not pay the deficit.
    budget = 6 - sum(turns)
    if budget <= 0:
        return set()
    modes = []
    for k in turns:
        for sign in (-1, 1):
            for fermion in (False, True):
                cost = (2 * k * sign + 6 * fermion) % 12 or 12
                if cost <= budget:
                    modes.append((cost, fermion))
    return {
        group
        for n in range(1, 1 + budget // 2)
        for group in combinations_with_replacement(sorted(set(modes)), n)
        if sum(c for c, _ in group) == budget
        and all(not f or group.count((c, f)) <= modes.count((c, f)) for c, f in group)
    }


def census():
    # Count possible costs and statistics, without multiplicities of vacua.
    return {
        t: b for t in combinations_with_replacement(range(4), 4) if any(t) and (b := balances(t))
    }


def scft_cost(rank, level):
    """SU(rank), bosonic level after decoupling adjoint fermions."""
    return (rank**2 - 1) * (F(1, 2) + F(level, rank + level))
