"""One-loop inverse matching for R405, allowing any single SM/MSSM transition."""
import json
import sys
from fractions import Fraction
from math import exp, log, pi, sqrt
from pathlib import Path

MZ, KAP = 91.1876, 5.27e17
A2 = 127.951*0.23121
AY = 127.951-A2
A3 = 1/0.1180
C2, C3 = 2/(12*pi), 3/(12*pi)


def length(u):
    return log(KAP*sqrt(4*pi/u)/MZ)


def root(f, lo=1.0, hi=100.0):
    assert f(lo) < 0 < f(hi)
    for _ in range(60):
        m = (lo+hi)/2
        if f(m) < 0:
            lo = m
        else:
            hi = m
    return (lo+hi)/2


def needed(dy, d2, d3):
    """Match the two nonabelian measurements; infer the U(1) level."""
    def t(u):
        return (u+d2+C2+length(u)/(2*pi)-A2)*(12*pi/25)

    def strong_minus_weak(u):
        return d3-d2+C3-C2+(-4*length(u)+t(u)/6)/(2*pi)

    u = root(lambda u: strong_minus_weak(u)-(A3-A2), hi=10000)
    split = t(u)
    at_string = AY-(11*length(u)-(25/6)*split)/(2*pi)
    return u, split, length(u), at_string/(u+dy), at_string


def band():
    """Necessary condition without using the strong coupling or d3."""
    # For |d2| <= 3 the minimal u is all MSSM and d2=+3.
    # The maximal u is all SM and d2=-3. Endpoint functions increase for u>=1.
    lo = root(lambda u: u+3+C2+length(u)/(2*pi)-A2)
    hi = root(lambda u: u-3+C2-(19/6)*length(u)/(2*pi)-A2)
    # AY-A2=(k-1)u+k*dy-d2+5*T/pi-C2 exactly. Use dy>=-4.
    numerator = AY-A2+3+4-5*length(hi)/pi+C2
    assert numerator > 0
    return 1+numerator/(lo-4)


def check(table):
    from strings4d.ky_running import run_down

    rows = json.loads(table.read_text())["full"]
    assert len(rows) == 42
    partitions = {0.3839: [], 1.2078: []}
    for row in rows:
        rec = row["result"]
        dy, dw, dc = [a/(4*pi) for a in rec["delta_total"]]
        assert abs(dw) <= 3 and dy >= -4
        supplied = float(Fraction(rec["ky"]))
        assert supplied >= 3
        u, t, total, ky, hyper_tree = needed(dy, dw, dc)
        partitions[rec["y"]].append((u, t, total, ky, supplied))
        if 0 <= t <= total:
            # Independent forward check against R402's one-loop implementation.
            a, _ = run_down(u, ky, MZ*exp(t), rec["delta_total"], False)
            assert max(abs(5*a[0]/3-AY), abs(a[1]-A2), abs(a[2]-A3)) < 1e-8
            required_dy = hyper_tree/supplied-u
            assert -26 < required_dy < -25
    weak = partitions[0.3839]
    better = partitions[1.2078]
    assert len(weak)+len(better) == 42 and weak and better
    assert all(t > total+7 for _, t, total, *_ in weak)
    assert all(1.7e9 < MZ*exp(t) < 1.8e9 and 1.36 < ky < 1.38 and supplied > 5
               for _, t, _, ky, supplied in better)
    assert band() < 2.2
    print("uniform kY upper bound in the threshold box:", band())
    print("out-of-domain branch:", len(weak), weak[0])
    print("interior transition:", len(better), better[0])


if __name__ == "__main__":
    check(Path(sys.argv[1]))
