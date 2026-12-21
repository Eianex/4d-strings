"""Sharp one-loop electroweak upper bound with arbitrary MSSM step masses."""
import json
import sys
from fractions import Fraction as F
from math import pi
from pathlib import Path

from astra17_susy_scale import A2, AY, C2, length, root


def fields():
    # Beyond the SM, with one complex extra Higgs doublet. Rows are
    # (multiplicity, colour dimension, weak dimension, weak index, Y, factor).
    # factor is 1/3 for a complex scalar and 2/3 for a Weyl fermion.
    for nc, nw, iw, y in (
        (3, 2, F(1, 2), F(1, 6)),
        (3, 1, 0, F(-2, 3)),
        (3, 1, 0, F(1, 3)),
        (1, 2, F(1, 2), F(-1, 2)),
        (1, 1, 0, F(1)),
    ):
        for _ in range(3):
            yield nc*nw*y*y/3, F(nc)*iw/3
    yield F(1, 6), F(1, 6)  # second Higgs scalar
    yield F(1, 3), F(1, 3)  # each of two higgsinos
    yield F(1, 3), F(1, 3)
    yield F(0), F(4, 3)  # wino; bino and gluino contribute zero to both


def bound(dy, dw):
    u_min = root(lambda u: u+dw+C2+length(u)/(2*pi)-A2)
    assert u_min+dy > 0
    return (AY-F(25, 3)*length(u_min)/(2*pi))/(u_min+dy), u_min


def check(table):
    beta = list(fields())
    assert tuple(map(sum, zip(*beta, strict=True))) == (F(25, 6), F(25, 6))
    assert 10+sum(min(by-bw, 0) for by, bw in beta) == F(22, 3)
    # The envelope is attained: every weak-charged extra is light,
    # every extra with positive differential beta is at string scale.
    light = [(by, bw) for by, bw in beta if bw > 0]
    assert sum(by for by, _ in light) == F(3, 2)
    assert all(by <= bw or bw == 0 for by, bw in beta)

    rows = json.loads(table.read_text())["full"]
    assert len(rows) == 42
    maxima, missing = [], []
    for row in rows:
        rec = row["result"]
        dy, dw, _ = [d/(4*pi) for d in rec["delta_total"]]
        ky = float(F(rec["ky"]))
        upper, u = bound(dy, dw)
        assert upper > 1+F(22, 3)/(4*pi)  # strictly monotone envelope above upper
        assert abs(u+dw+C2+length(u)/(2*pi)-A2) < 1e-10
        assert abs(upper*(u+dy)+F(25, 3)*length(u)/(2*pi)-AY) < 1e-10
        assert upper < ky
        maxima.append(upper)
        required_dy = (AY-F(25, 3)*length(u)/(2*pi))/ky-u
        missing.append(required_dy-dy)
    print("Maximum electroweak levels over 42 rows:", min(maxima), max(maxima))
    print("Least additional downward shift in dY:", max(missing))
    print("Uniform box maxima (dY >= -4 or >= -2, |d2| <= 3):",
          bound(-4, 3)[0], bound(-2, 3)[0])
    assert max(maxima) < 2.30 and max(missing) < -5
    assert bound(-4, 3)[0] < F(19, 6)
    assert bound(-2, 3)[0] < F(27, 10)


if __name__ == "__main__":
    check(Path(sys.argv[1]))
