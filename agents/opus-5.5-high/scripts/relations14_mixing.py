# ruff: noqa: E501, E741
r"""Mixing matrices when the up and the down couplings keep different subgroups of the group of order 648  (task relations-14, declared test D3)

If the up couplings are kept by g_u and the down ones by g_d, Y Y^dagger commutes with each, so the left rotations are the eigenvectors of g_u and g_d.  With three different eigenvalues on both sides |V| is a number; with two equal ones
only the vector of the third is fixed (one row, one column or one element).  Rows and columns come in any order.
Run: python relations14_mixing.py [OUT.json]
"""
import itertools
import json
import sys

import numpy as np
from relations14_group import close, fields_group, pkey, spectrum_type

DATA = np.array([[.9737, .225, .0037], [.225, .9735, .0418], [.0086, .0411, .9991]])   # |V| at low scale: u c t x d s b


def bases():
    """Unitary bases (up to phases and order) of the elements with three different eigenvalues, and the single vectors of the others."""
    gens, _ = fields_group()
    G = close([m[:3, :3] for m in gens], pkey)
    full, one = {}, {}
    for m in G.values():
        t = spectrum_type(m)
        if t == "scalar":
            continue
        w, v = np.linalg.eig(m)
        if t == "three different":
            v = v / np.linalg.norm(v, axis=0)
            full.setdefault(tuple(sorted(pkey(np.outer(x, x.conj())) for x in v.T)), v)
        else:
            i = next(i for i in range(3) if sum(abs(w[i] - w) < 1e-6) == 1)
            x = v[:, i] / np.linalg.norm(v[:, i])
            one.setdefault(pkey(np.outer(x, x.conj())), x)
    return list(full.values()), list(one.values())


def canon(A):
    return min(tuple(np.round(A[list(p)][:, list(q)], 4).ravel().tolist()) for p in itertools.permutations(range(3)) for q in itertools.permutations(range(3)))


def distance(A):
    """Best order of rows and columns: largest |difference| with the data."""
    return min((float(np.abs(A[list(p)][:, list(q)] - DATA).max()), A[list(p)][:, list(q)].round(4).tolist()) for p in itertools.permutations(range(3)) for q in itertools.permutations(range(3)))


if __name__ == "__main__":
    F, O = bases()
    print("bases fixed by one element:", len(F), " single vectors:", len(O))
    M = {}
    for a, b in itertools.product(F, F):
        A = np.abs(a.conj().T @ b)
        M.setdefault(canon(A), A)
    res = sorted(distance(A) for A in M.values())
    print("different |V| with both sides fixed:", len(M))
    for d, A in res[:6]:
        print("  largest difference with the data", round(d, 4), A)
    el = sorted({x for k in M for x in np.round(k, 3).tolist()})
    print("values of one element:", el)
    hit = [A for A in M.values() for p in itertools.permutations(range(3)) for q in itertools.permutations(range(3)) if abs(A[p[0], q[1]] / .225 - 1) < .1 and abs(A[p[1], q[2]] / .0418 - 1) < .2]
    print("hits (V_us 10 %, V_cb 20 %):", len(hit), " correctable (all within 0.05):", sum(d < .05 for d, _ in res))
    half = sorted({tuple(np.sort(np.round(np.abs(a.conj().T @ x), 4)).tolist()) for a in F for x in O})
    print("one side fixed, one vector on the other (a row or a column):", len(half), half)
    single = sorted({round(float(abs(np.vdot(x, y))), 4) for x in O for y in O})
    print("one vector on each side (one element):", single)
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as fh:
            json.dump({"matrices": [np.round(A, 6).tolist() for A in M.values()], "nearest": res[:6], "elements": el, "rows": half, "single": single}, fh)
