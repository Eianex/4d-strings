# ruff: noqa: E501, E741
r"""Checks of task turn-theorem on the stored strings: masses for fermions in the untwisted sector, and the group bound  (R9660 on).

mass(case, v): number of massless untwisted scalars of a plane with angle other than 1/2 that couple two massless untwisted fermions.  Rule in the untwisted sector (k = 0): p1 + p2 + p3 = 0 and r1 + r2 + r3 = 0 on the three planes, both fermions with the same hand (4 x 4 x 6 of SU(4)); the coupling is a structure constant, not zero.
bound(): S >= 1 for all the elements of a finite group of right turns gives trace <= 0 on the 8 transverse directions, so |G| (D - 2) <= 8.
Run: python FILE Z6I.json
"""
import json
import sys

import numpy as np
from turn_theorem_spectrum import TOL, String


def mass(case, v):
    return couplings(String(case, v).sector(0))


def couplings(states):
    s = [x for x in states if abs(x[4]) < TOL and x[0].any()]
    sca = [(p, r) for p, k, r, b, _ in s if b and abs(r[0]) < .4 and not np.abs(k).max() > 1e-6]
    fer = [(p, r) for p, k, r, b, _ in s if not b and np.abs(k).max() < 1e-6]
    fer = [(p, r[1:]) for p, r in fer if r[0] > 0]
    key = {(tuple(np.round(p, 4) + 0.), tuple(np.round(r, 4) + 0.)) for p, r in fer}
    planes = {}
    for p, r in sca:
        n = sum((tuple(np.round(-p - q, 4) + 0.), tuple(np.round(-r[1:] - t, 4) + 0.)) in key for q, t in fer)
        i = int(np.abs(r[1:]).argmax())
        planes[i] = planes.get(i, 0) + (n > 0)
    return {"scalars": len(sca), "scalars with a mass coupling, by plane": planes}


def bound(steps=48):
    """Largest sum of cosines of three angles in [0, 1/2] whose sum is 1 or more."""
    a = np.arange(steps // 2 + 1) / steps
    x, y, z = np.meshgrid(a, a, a, indexing="ij")
    ok = x + y + z >= 1 - 1e-12
    return float((np.cos(2 * np.pi * x) + np.cos(2 * np.pi * y) + np.cos(2 * np.pi * z))[ok].max())


if __name__ == "__main__":
    print("largest sum of cosines", bound())
    for r in json.load(open(sys.argv[1]))["rows"]:
        if not any(k for a, k in r["scalars"].items() if int(a) % 2):
            print(r["group"], mass("z6i", r["v"]))
