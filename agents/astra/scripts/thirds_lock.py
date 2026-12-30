"""R8395. Untwisted current doublets. Phases in sixths, roots in simple coordinates."""

import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path

# Local data extracted by verify_archive. The second weak block reverses the roots.
H = ((192, 384), (384, 192), (144, 288), (144, 288))
S = ((336, 672), (672, 336), (0, 0), (0, 0))
Y6 = ((-1, -2), (-2, -1), (0, 0), (0, 0))
A = (0, 1, 1, -2)
B = (0, 2, -2, 0)
ROOTS = ((1, 0), (0, 1), (1, 1))


def dot(x, y):
    a, b = x
    c, d = y
    return (2 * a - b) * c + (2 * b - a) * d


def phase(x, r):
    n = 6 * dot(x, r)
    assert n % 432 == 0
    return (n // 432) % 6


def matches(turn, shift=2, second=None, s=2):
    """One entry per complex doublet, NOT per component. Sign + is Y=-1/2."""
    return [
        (i, sign, parity)
        for i, t in enumerate(turn)
        for sign, parity in product((1, -1), (0, 1))
        if (t + sign * shift + 3 * parity) % 6 == 0
        and (second is None or (second[i] + sign * s) % 6 == 0)
    ]


def twists():
    """Adapt complex orientation to one preserved spinor, one exterior plane marked."""
    for tail in product(range(6), repeat=3):
        if sum(tail) % 6 == 0:
            yield (0, *tail)


def vacuum(turn):
    return -F(1, 2) + sum(F(min(t % 6, (-t) % 6), 12) for t in turn)


def verify_archive(path):
    data = Path(path)
    m = next(
        x
        for x in json.loads((data / "a2cubed_wide.json").read_text())["models"]
        if x["key"] == "551D40AD725A"
    )
    f = json.loads((data / "a2cubed_551D40AD725A_fields.json").read_text())

    def pairs(v):
        return tuple(tuple(v[i : i + 2]) for i in (6, 18, 14, 20))

    assert pairs(m["432 h"]) == H and pairs(m["432 s"]) == S
    assert (
        pairs([6 * F(str(x)).limit_denominator(432) for x in f["6Y functional (6 q gram y / 432)"]])
        == Y6
    )
    seen = {}
    for i, x in enumerate(f["fields"]):
        q = x["charge"]
        if x["n"] != [0, 0] or any(q[:6] + q[8:18] + q[20:]) or not any(q):
            continue
        assert x["r"] == [0, 6, 0]
        u, v = pairs(q)[:2]
        assert v == u[::-1] and pairs(x["odd"])[:2] == (tuple(-z for z in u), v)
        seen[i] = u
    assert seen == {12: (216, 216), 13: (0, 216)}
    return seen
