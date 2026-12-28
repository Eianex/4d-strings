# ruff: noqa: E501, E731, E741
r"""D = 0: which neutral states can have a vev  (task asym-planes, part 4)

sum c_i p_i = - k A, A = sum of all charges (Fayet-Iliopoulos), c_i >= 0, k > 0.
"""
import numpy as np
from scipy.optimize import linprog


def flat(q, A, few=False):
    """(solvable, indices that can be non-zero)."""
    if not len(q):
        return False, []
    _, sv, vt = np.linalg.svd(np.vstack([q, A[None]]), full_matrices=False)
    vt = vt[sv > 1e-6]                                                 # orthonormal basis of the span: no redundant equations
    q, A = q @ vt.T, A @ vt.T
    s = 1 / np.abs(A).max()
    r = linprog(np.zeros(len(q)), A_eq=q.T, b_eq=-A * s, bounds=(0, None))
    if r.status:
        return False, []
    if few:                                                            # a vertex: few states
        r = linprog(np.ones(len(q)), A_eq=q.T, b_eq=-A * s, bounds=(0, None), method="highs-ds")
        return True, [i for i in range(len(q)) if r.x[i] > 1e-9]
    # largest support: maximise sum of min(c_i, 1) after scaling
    n = len(q)
    r = linprog(-np.r_[np.zeros(n + 1), np.ones(n)], A_eq=np.c_[q.T, A * s, np.zeros((q.shape[1], n))], b_eq=np.zeros(q.shape[1]),
                A_ub=np.c_[-np.eye(n), np.zeros(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(1e-2, None)] + [(0, 1)] * n)
    if r.status:                                                       # numerical edge: keep the support of the first solution, checked
        x = linprog(np.zeros(len(q)), A_eq=q.T, b_eq=-A * s, bounds=(0, None)).x
        on = [i for i in range(n) if x[i] > 1e-7]
        return bool(np.abs(x[on] @ q[on] + A * s).max() < 1e-5), on
    return True, [i for i in range(n) if r.x[i] > 1e-7]
