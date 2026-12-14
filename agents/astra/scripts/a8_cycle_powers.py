"""Test on all generators fixed by each power, including mixed glue."""
import math
import pickle
from collections import Counter

import sympy as sp

from strings4d.lattice_lift import StandardLift
from strings4d.niemeier_a8 import frame_actions
from strings4d.niemeier_a8_model import ORTHO, GluedModelA8


def cycle_sign(act, p, k):
    start = exponent = 0
    for component in act.cycles:
        for c in component.returns:
            d = math.gcd(c, k)
            # d subcycles have identical determinant, including wraps of the sign.
            if (c // d - 1 + (c - 1) * (k // d)) % 2:
                assert d % 2 == 0
                exponent += sum(p[start + j] - p[start] for j in range(d))
            start += c
    assert exponent % 1 == 0
    return exponent % 2


def check(model):
    a = model.action_in_basis(1)
    right = sp.diag(sp.eye(24), model.theta)
    r = model.coords * right * model.form * model.coords.T * model.gram.inv()
    assert all(t.is_integer for t in r)
    full = StandardLift(a, model.gram)
    separate = StandardLift(r, model.gram)
    result = Counter()
    for k in range(1, 7):
        fixed, signs = full.power_character(k)
        left = fixed * model.coords[:, :24] * ORTHO
        for i, sign in enumerate(signs):
            s = separate.power_sign(list(fixed.row(i)), k)
            t = cycle_sign(model.act, left.row(i), k)
            assert sign == (s + t) % 2, (k, i, sign, s, t)
            result[k, int(t)] += 1
    return result


if __name__ == "__main__":
    with open("local/scratch/a8_groups.pkl", "rb") as file:
        groups = pickle.load(file)
    total = Counter()
    for ai, act in enumerate(a for a in frame_actions() if len(a.cycles) == 3):
        for planes in sorted(groups[ai].values(), key=len, reverse=True):
            total.update(check(GluedModelA8(*planes[0], act)))
        print(ai, total, flush=True)
