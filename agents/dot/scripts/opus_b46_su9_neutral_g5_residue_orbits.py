"""Audit the ordinary-label symmetries of the first W18 cutoff residue."""

import argparse
import json
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

ORDINARY = (3, 7, 11, 15, 16, 17)
AXIAL = {11: 15, 15: 11}
REFLECTION = {3: 7, 7: 3, 11: 15, 15: 11, 16: 17, 17: 16}


def transport(s, p):
    return tuple(sorted(p.get(j, j) for j in s))


def orbit_check():
    masks = {(), *combinations(ORDINARY, 2), (3, 7, 16, 17)}
    orbits = {
        frozenset(
            (
                s,
                transport(s, AXIAL),
                transport(s, REFLECTION),
                transport(transport(s, AXIAL), REFLECTION),
            )
        )
        for s in masks
    }
    assert set().union(*orbits) == masks
    expected = {
        (): 1,
        (3, 7): 1,
        (11, 15): 1,
        (16, 17): 1,
        (3, 7, 16, 17): 1,
        (3, 17): 2,
        (3, 16): 2,
        (3, 11): 4,
        (11, 16): 4,
    }
    assert {min(o): len(o) for o in orbits} == expected
    for orbit in sorted(orbits, key=min):
        print(min(orbit), len(orbit), sorted(orbit))


def right_axial_check():
    fixture = Path(__file__).resolve().parents[1] / "data" / "opus_b46_su9_g5_pair_kinematics.json"
    d = json.loads(fixture.read_text())
    a, b = 11, 15
    assert d["legs"][a] == d["legs"][b]
    assert d["momenta"][a] == d["momenta"][b]
    R = d["right_base"]
    assert F(R[a][b]) == 0
    assert all(R[a][i] == R[b][i] for i in range(18) if i not in (a, b))
    G = tuple(tuple(map(F, row)) for row in d["gram"])
    P = tuple(tuple(map(F, row)) for row in d["momenta"])
    for k, bank in enumerate(d["currents"]):
        for row in bank:
            r = tuple(map(F, row))
            u = []
            for j in (a, b):
                u.append(
                    sum(r[i] * G[i][m] * P[j][m] for i in range(6) for m in range(6))
                    + F(d["legs"][j][2][k])
                    + 1
                )
            assert u[0] == u[1] and u[0].denominator == 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-left", action="store_true")
    args = parser.parse_args()
    orbit_check()
    right_axial_check()
    if args.verify_left:
        from opus_b46_su9_neutral_g5_angular_jet import context

        _, L, *_ = context()
        assert L[11, 15] == 0
        assert all(L[11, j] == L[15, j] for j in range(18) if j not in (11, 15))
        print("full pinned left monodromy rows agree")


if __name__ == "__main__":
    main()
