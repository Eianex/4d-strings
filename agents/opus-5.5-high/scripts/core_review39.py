"""core-review39: exact closure of the field lists of Lemmas 4 and 6 of core-final @ 2e89b202.

For a primary K of weights (h, b) the flight kills some whole modes K[n, s].  From
[L_m, K[n, s]] = ((h-1)m - n) K[n+m, s] and its mirror, every zero spreads.  We ask which
whole modes survive, class by class, for all K with h - b integer and total weight <= 3.
Integers and fractions only.
"""

from fractions import Fraction as F

W = 6  # window of modes; the verdict must not change between W and W + 2


def survivors(h, b, start, w=W):
    """Whole modes not forced to zero when every mode (n, s) with start(n, s) vanishes."""
    # a one-sided field has only the zero mode on the other side
    rng = range(-w, w + 1)
    modes = {(n, s) for n in (rng if h else (0,)) for s in (rng if b else (0,))}
    zero = {m for m in modes if start(*m)}
    todo = list(zero)
    while todo:
        n, s = todo.pop()
        for m in range(-2 * w, 2 * w + 1):
            for new, coef in (
                ((n + m, s), (h - 1) * m - n if h else 0),
                ((n, s + m), (b - 1) * m - s if b else 0),
            ):
                if coef != 0 and new in modes and new not in zero:
                    zero.add(new)
                    todo.append(new)
    return modes - zero


def both(n, s):
    return n == 0 and s == 0


# X part of the field -> which whole modes of the rest K the flight reads without enough z
CLASSES = {
    "K": (0, 0, both),
    "dX K": (1, 0, lambda n, s: s == 0),
    "dbX K": (0, 1, lambda n, s: n == 0),
    "dX dX K": (2, 0, lambda n, s: s == 0),
    "dbX dbX K": (0, 2, lambda n, s: n == 0),
    "dX dbX K": (1, 1, lambda n, s: n != 0 and s != 0),
}


def table(total):
    rows = []
    for name, (x, y, start) in CLASSES.items():
        rest = F(total) - x - y
        if rest <= 0:
            continue
        for twice in range(int(2 * rest) + 1):
            h = F(twice, 2)
            b = rest - h
            if (h - b).denominator != 1:
                continue
            left = [len(survivors(h, b, start, w)) for w in (W, W + 2)]
            rows.append((name, h, b, "all zero" if left == [0, 0] else "something survives"))
    return rows


if __name__ == "__main__":
    for total in (1, 2, 3):
        print(f"total weight {total}")
        for name, h, b, verdict in table(total):
            print(f"  {name:10s} rest ({h}, {b}): {verdict}")
    # non-integer total weight below 2: only h = b is allowed when |h - b| < 1
    for w in (F(1, 2), F(4, 5), F(3, 2), F(9, 5)):
        assert not survivors(w / 2, w / 2, both), w
    print("K alone, h = b, total 1/2, 4/5, 3/2, 9/5: all zero")
