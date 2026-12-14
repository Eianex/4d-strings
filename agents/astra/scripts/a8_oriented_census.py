"""Oriented g-sector checks for the 35 plane representatives of #111."""
import pickle
from collections import Counter

import sympy as sp

from strings4d.a8_shift_frame import ShiftFrame
from strings4d.leech_plane import DET_PRIME
from strings4d.niemeier_a8 import frame_actions
from strings4d.niemeier_a8_model import ORTHO, GluedModelA8
from strings4d.repaired_lift import RepairData, admissible_fast, is_vector_like


def census(act, plane):
    model = GluedModelA8(*plane, act)
    rd = RepairData(model)
    cosets = {}
    for h in admissible_fast(rd):
        cosets.setdefault(rd.coset_key(h), h)
    frame = ShiftFrame(model, act.coordinate_permutation(), rd, next(iter(cosets.values())))
    fixed = rd.k1 * model.coords[:, :24] * ORTHO
    angles = frame.cycle_shift() - frame.h * model.coords[:, :24] * ORTHO
    sizes = [c for component in act.cycles for c in component.returns for _ in range(c)]
    result = Counter()
    for h in cosets.values():
        shift = h * model.coords[:, :24] * ORTHO + angles
        original = rd.g_sector(h)
        chiral = not is_vector_like(original)
        states = frame.g_sector(shift)
        charges = Counter(tuple(p * fixed.T) for p in states)
        multiplicity = sp.sqrt(DET_PRIME[1] / abs(rd.g1.det()))
        assert charges == {q: n * multiplicity for q, n in Counter(original).items()}, (
            len(states), len(original), multiplicity)
        colours = []
        blocks = frame.current_blocks(shift)
        for indices in blocks:
            if len(indices) == 3:
                colours.append(tuple(sorted(sizes[i] for i in indices)))
                if chiral:
                    assert all(len({p[i] for i in indices}) == 1 for p in states)
        basis = frame.abelian_basis(shift)
        assert basis.rows == len(blocks) - 5
        abelian = [tuple(p * basis.T) for p in states]
        assert all((6*x).is_integer for q in abelian for x in q)
        full = [tuple(p) for p in states]
        result[chiral, not is_vector_like(abelian), not is_vector_like(full),
               tuple(sorted(colours)), len(states)] += 1
    return result


if __name__ == "__main__":
    with open("local/scratch/a8_groups.pkl", "rb") as file:
        groups = pickle.load(file)
    total = Counter()
    for ai, act in enumerate(a for a in frame_actions() if len(a.cycles) == 3):
        for gi, planes in enumerate(sorted(groups[ai].values(), key=len, reverse=True)):
            counts = census(act, planes[0])
            total.update(counts)
            print(ai, gi, counts, flush=True)
    print(total)
