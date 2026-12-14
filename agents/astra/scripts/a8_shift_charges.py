"""Inspect chiral cosets by group. Arguments: action, group, [coset limit], [candidate limit]."""

import pickle
import sys
from collections import Counter
from itertools import product
from math import isqrt, prod

import sympy as sp

from strings4d.a8_shift_frame import (
    ShiftFrame,
    dynkin_labels,
    find_shift_vectors,
    positive,
    simple_components,
)
from strings4d.leech_plane import nsv_degeneracy
from strings4d.niemeier_a8 import frame_actions
from strings4d.niemeier_a8_model import GluedModelA8
from strings4d.repaired_lift import RepairData, admissible_fast, is_vector_like


def su2_multiplets(states, components):
    """Joint SU(2) irreducible dimensions and their multiplicities, with U(1) charges summed."""
    roots = sp.Matrix.vstack(*(c[0] for c in components)) if components else sp.zeros(0, 27)
    weights = Counter(tuple(p * roots.T) for p in states)
    multiplets = {}
    for weight in weights:
        if any(x < 0 for x in weight):
            continue
        # The difference of multiplicities at w and w+2 removes higher SU(2)
        # representations. Apply the difference once in each simple factor.
        multiplicity = 0
        for step in product(range(2), repeat=len(weight)):
            higher = tuple(x + 2 * d for x, d in zip(weight, step, strict=True))
            multiplicity += (-1)**sum(step) * weights[higher]
        assert multiplicity >= 0
        if multiplicity:
            multiplets[tuple(x + 1 for x in weight)] = multiplicity
    assert sum(prod(rep) * n for rep, n in multiplets.items()) == len(states)
    return multiplets


def main():
    action_id, group_id = map(int, sys.argv[1:3])
    coset_limit = int(sys.argv[3]) if len(sys.argv) > 3 else 99
    candidate_limit = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    with open('local/scratch/a8_groups.pkl', 'rb') as handle:
        groups = pickle.load(handle)
    act = [a for a in frame_actions() if len(a.cycles) == 3][action_id]
    _, planes = sorted(groups[action_id].items(), key=lambda x: -len(x[1]))[group_id]
    model = GluedModelA8(*planes[0], act)
    repair = RepairData(model)
    multiplicity_squared = nsv_degeneracy(model, 1)
    multiplicity = isqrt(multiplicity_squared)
    assert multiplicity**2 == multiplicity_squared
    cosets = {}
    for h in admissible_fast(repair):
        cosets.setdefault(repair.coset_key(h), h)
    shells = None
    checked = 0
    for key, h in cosets.items():
        if checked >= coset_limit:
            break
        original = repair.g_sector(h)
        if is_vector_like(original):
            continue
        checked += 1
        frame = ShiftFrame(model, act.coordinate_permutation(), repair, h)
        if shells is None:
            shells = frame._short()
        else:
            frame._n2, frame._n4 = shells
        candidates = find_shift_vectors(frame, limit=candidate_limit, require_phases=True)
        if not candidates:
            print('No candidate on grid for', key, flush=True)
            continue
        # Selection is independent of the original massless count.
        v = candidates[0]
        states = frame.g_sector(v)
        counts = [len(states)] + [len(frame.g_sector(other)) for other in candidates[1:]]
        print('coset', key, 'counts', counts, 'expected', len(original) * multiplicity, flush=True)
        components = simple_components(positive(frame.unbroken_roots(v)))
        if all(len(c) == 1 for c in components):
            print('joint SU(2) dimensions and multiplicities', su2_multiplets(states, components))
        labels = [dict(dynkin_labels(states, c)) for c in components]
        print('first candidate: gauge', 22 + 2 * sum(map(len, components)), 'vs', frame.gauge_dim,
              'labels', labels, flush=True)


if __name__ == '__main__':
    main()
