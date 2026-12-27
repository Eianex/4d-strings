# ruff: noqa: E501
"""What the colour and weak parts of a term do when fields of ONE gauge multiplet are exchanged (task sign-fix).

W is a polynomial in commuting superfields. For fields with colour or weak isospin the commuting objects are the components with hidden AND Standard Model indices, so an exchange of two
copies of a multiplet moves both. Two weak doublets meet in eps_ab, which is odd: their hidden part must be odd too. The same holds for u d d (eps_abc) and for Q Q Q L (matrices).
The programs of the wide search summed the hidden part alone over the orders of equal multiplets, as if the fields were neutral.

rho(labels, order)  labels: (l1, l2, t) of each charged leg (Dynkin labels of colour and weak isospin); order: slot k of the invariant holds the leg order[k].
                    The matrix R with S_b(legs in the slots) = sum_c R[b, c] S'_c(legs as given), in orthonormal bases S, S' of the invariants. One invariant: a sign.
OLD                 True with SM_EXCHANGE=old in the environment: the behaviour before this task (commuting hidden vectors).
"""

import itertools
import os
from functools import lru_cache

import numpy as np

OLD = os.environ.get("SM_EXCHANGE") == "old"

E12, E23 = np.zeros((3, 3)), np.zeros((3, 3))
E12[0, 1] = E23[1, 2] = 1


def legwise(mats):
    """Sum over the legs of the matrix of each leg, identity on the others."""
    dims, out = [len(m) for m in mats], 0
    for k, m in enumerate(mats):
        out = out + np.kron(np.kron(np.eye(int(np.prod(dims[:k]))), m), np.eye(int(np.prod(dims[k + 1 :]))))
    return out


@lru_cache(None)
def irrep(lab):
    """Raising and lowering matrices of the irrep with Dynkin labels LAB of SU(2) (one label) or SU(3) (two), real, F = E^T."""
    # (raising matrices, position of the highest vector) of each box: doublet; triplet; antitriplet (the dual, -E^T, highest vector e3*)
    box = [([np.array([[0.0, 1], [0, 0]])], 0)] * lab[0] if len(lab) == 1 else [([E12, E23], 0)] * lab[0] + [([-E12.T, -E23.T], 2)] * lab[1]
    n, base, high = len(lab), [b for b, _ in box], [h for _, h in box]
    if not base:
        return [np.zeros((1, 1))] * n
    up = [legwise([b[a] for b in base]) for a in range(n)]
    dims = [len(b[0]) for b in base]
    v = np.zeros(dims)
    v[tuple(high)] = 1
    q, todo = [v.ravel()], [v.ravel()]
    assert max(np.abs(u @ q[0]).max() for u in up) < 1e-12
    while todo:
        x = todo.pop()
        for u in up:
            y = u.T @ x
            for z in q:
                y = y - z * (z @ y)
            if np.linalg.norm(y) > 1e-9:
                y = y / np.linalg.norm(y)
                q.append(y)
                todo.append(y)
    q = np.array(q)
    return [q @ u @ q.T for u in up]


@lru_cache(None)
def invariants(labs):
    """Orthonormal invariants of the ordered product of irreps LABS: array (number, dimensions of the legs)."""
    r = [irrep(x) for x in labs]
    m = np.vstack([w for a in range(len(labs[0])) for e in [legwise([x[a] for x in r])] for w in (e, e.T)])
    _, s, v = np.linalg.svd(m)
    k = int((s > 1e-9).sum())
    return v[k:].reshape(-1, *(len(x[0]) for x in r))


@lru_cache(None)
def rho(labels, order):
    out = np.eye(1)
    for cut in (slice(0, 2), slice(2, 3)):
        labs = tuple(tuple(x[cut]) for x in labels)
        s, t = invariants(labs), invariants(tuple(labs[i] for i in order))
        out = np.kron(out, np.tensordot(np.transpose(t, (0, *(1 + np.argsort(order)))), s, (list(range(1, s.ndim)),) * 2))
    return out


def matters(labels):
    """Can the exchange of the charged legs (labels LABELS) change a term? With two legs of equal labels, also of different multiplets: there it only fixes the relative
    sign of the entries of one invariant (H in A, L in B against L in A, H in B)."""
    c = [x for x in labels if charged(x)]
    return not OLD and len(set(c)) < len(c)


def charged(lab):
    return any(lab[:3])


def test():
    """The representation property and the known cases."""
    d, t, tb, q = (0, 0, 1), (1, 0, 0), (0, 1, 0), (0, 1, 1)
    assert np.allclose(rho((d, d), (1, 0)), -1)
    assert np.allclose(rho((t, t, t), (0, 2, 1)), -1) and np.allclose(rho((t, t, t), (1, 2, 0)), 1)
    assert np.allclose(rho(((1, 1, 0),) * 2, (1, 0)), 1) and np.allclose(rho(((0, 0, 2),) * 2, (1, 0)), 1)
    assert np.allclose(rho((q, q, tb), (1, 0, 2)), 1)  # Q Q D: colour odd, weak odd
    assert rho((t, t), (1, 0)).size == 0 and rho((d, d, d), (1, 0, 2)).size == 0
    n = 0
    for labs in ((q, q, q, d), (d, d, d, d), (t, t, tb, tb), ((1, 1, 0),) * 3, ((0, 0, 2),) * 3):
        ok = [p for p in itertools.permutations(range(len(labs))) if all(labs[i] == labs[j] for i, j in enumerate(p))]
        for a, b in itertools.product(ok, ok):
            assert np.allclose(rho(labs, a) @ rho(labs, b), rho(labs, tuple(a[i] for i in b))) or np.allclose(rho(labs, b) @ rho(labs, a), rho(labs, tuple(a[i] for i in b)))
            n += 1
    assert rho((q, q, q, d), (0, 1, 2, 3)).shape == (2, 2)
    print("sm_exchange: known cases right,", n, "products of permutations right")


if __name__ == "__main__":
    test()
