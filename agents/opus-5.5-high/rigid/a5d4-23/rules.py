# ruff: noqa  (scratch)
"""Block rule (strings4d.class_v_sources.factor_allowed) with the reason of failure."""
from strings4d.a8_balance import right_sums
from strings4d.a8_masses import h_total

def why(term):
    h = h_total(*term)
    if not all(x.is_integer for x in h):
        return 'h-frac', h, None
    if not all(x >= 1 for x in h):
        return 'h<1', h, None
    first, second, third = (int(x) - 1 for x in h)
    need = tuple(-sum(row) for row in zip(*(v.right for v in term), strict=True))
    x, y, z = need[:3]
    if x + y + z or x % 6 or y % 6:
        return 'A2-cong', h, need
    total = second + y // 6 - x // 6
    if total % 3:
        return 'A2-mod3', h, need
    if min(total // 3, total // 3 - y // 6, total // 3 + x // 6) < 0:
        return 'A2-count', h, need
    if (0, 0, 0) + need[3:] not in right_sums((first, 0, third)):
        return 'D4', h, need
    return 'pass', h, need
