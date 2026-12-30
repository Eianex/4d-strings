# ruff: noqa: E501, E701, E702, E741
r"""CORE-70, check, part two: exact zero test of long terms with the vertex operators of the first program (m30_quartic), summed with whole arrays  (report core-check70.md)

A term vanishes if, for some order of its fields (six are tried), the sum over all choices of the roots in the picture changes is identically zero.  None = too many choices, not decided.
six     the terms of six neutral fields that the rules of core_check70.py allow: how many vanish; the answer depends only on the types of the fields
pairs   least orders of the extra pairs at the point up to eight values with the terms that vanish left out
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> python core_check70_zero.py <command>      (each about one minute, 22 s of it loading the string)
"""

import itertools
import sys
import time
from collections import Counter
from functools import lru_cache

import numpy as np
from core_charm56 import Exact, string
from core_check70 import (
    CL,
    ON,
    S3,
    SG,
    T0,
    H,
    K,
    Mono,
    Q,
    allowed,
    families,
    kinds,
    point_values,
    value,
    why,
)
from scipy.optimize import linear_sum_assignment

q = Exact(string()).q
nP = q.np


@lru_cache(None)
def opts(i, pic):
    """[(vector, cocycle exponents, weight)] of the field i in the picture pic"""
    if pic == "p":
        return [(q.fp[i], q.co(q.fp[i])[0], 1.0)]
    if pic == "m":
        return [(q.fm[i], q.co(q.fm[i])[0], 1.0)]
    if pic == "b":
        return [(q.b1[i], q.co(q.b1[i])[0], 1.0)]
    out = []
    for a, r, v in q.pc:
        e = -float((v * q.d) @ q.b1[i])
        if e < 1e-6 and abs(q.C[a, r]) > 1e-12:
            out.append((q.b1[i] + v, q.co(q.b1[i] + v)[0], complex(q.C[a, r]) * q.eps(q.co(v)[0], q.co(q.b1[i])[0])))
    return out


@lru_cache(None)
def link(i, x, j, y):
    A, B = opts(i, x), opts(j, y)
    return (np.array([[np.angle(complex(q.eps(a[1], b[1]))) for b in B] for a in A]), np.array([[round(-12 * float((a[0][nP:] * q.d[nP:]) @ b[0][nP:])) for b in B] for a in A]))


RN = np.random.default_rng(5).integers(1, 2**50, size=(14, 14))


def zero(f, limit=4e5):
    """does the right-moving integrand of the fields f (fermion, fermion, boson, zero pictures) vanish identically?"""
    pics = ["p", "m", "b"] + ["0"] * (len(f) - 3)
    sz = [len(opts(i, x)) for i, x in zip(f, pics, strict=False)]
    if np.prod([float(s) for s in sz]) > limit:
        return None
    idx = np.zeros((1, 0), int)
    lw = np.ones(1, complex)
    ph = np.zeros(1)
    key = np.zeros(1, np.int64)
    mom = np.zeros((1, len(q.b1[0])))
    for k, (i, x) in enumerate(zip(f, pics, strict=False)):
        O = opts(i, x)
        n = len(O)
        m = len(idx)
        a = np.repeat(np.arange(m), n)
        b = np.tile(np.arange(n), m)
        p = ph[a].copy()
        ky = key[a].copy()
        for j in range(k):
            t, r = link(f[j], pics[j], i, x)
            p += t[idx[a, j], b]
            ky += r[idx[a, j], b] * RN[j, k]
        lw = lw[a] * np.array([o[2] for o in O])[b]
        mom = mom[a] + np.array([o[0] for o in O])[b]
        idx = np.c_[idx[a], b]
        ph = p
        key = ky
    ok = abs(mom[:, :-1]).max(1) < 1e-6
    if not ok.any():
        return True
    w = lw[ok] * np.exp(1j * ph[ok])
    u, inv = np.unique(key[ok], return_inverse=True)
    s = np.zeros(len(u), complex)
    np.add.at(s, inv, w)
    return bool(abs(s).max() < 1e-8)


def van(f, tries=6):
    r = np.random.default_rng(0)
    seen = None
    for _ in range(tries):
        # cheapest fields in picture 0
        g = list(r.permutation(f))
        z = zero(tuple(int(i) for i in g))
        if z:
            return True
        if z is False:
            seen = False
    return seen


def typ(i):
    return (int(K[i]), int(CL[i]), int(SG[i]), int(S3[i]), int(H[i][2] // 6) if K[i] == 0 else 0)


memo = {}


def dead(f):
    k = tuple(sorted(map(typ, f)))
    if k not in memo:
        memo[k] = van(f)
    return memo[k]


def six():
    M, c = Mono(np.flatnonzero((Q == 0).all(1)).tolist(), 3), Counter()
    for m in M((), 6).tolist():
        if why(m) is None:
            c["vanish" if dead(tuple(m)) else "do not vanish"] += 1
    print("six neutral fields, allowed by all the rules:", dict(c), "| types", len(memo), round(time.time() - T0), "s")


def pairs(only=""):
    v, M = point_values(), Mono(ON, 4)
    for kind, (A, B) in kinds().items():
        if only not in kind:
            continue
        c, L = Counter(), np.full((len(A), len(B)), 99)
        for (i, a), (j, b) in itertools.product(enumerate(A), enumerate(B)):
            for n in range(1, 9):
                good = False
                for fam, ms in families((a, b), allowed((a, b), M((a, b), n))[0]).items():
                    x, big = value((a, b), fam, v)
                    if abs(x) > 1e-7 * big:
                        z = {dead((a, b, *m)) if n > 1 else False for m in ms}
                        c[n, "vanish" if z == {True} else "do not vanish" if z == {False} else "not decided"] += 1
                        good |= z != {True}
                if good:
                    L[i, j] = n
                    break
        i, j = linear_sum_assignment(np.minimum(L, 40))
        print(kind, "| orders (99: none to eight values)", sorted(L[i, j].tolist()), "| groups of terms tested", dict(sorted(c.items())), round(time.time() - T0), "s", flush=True)


if __name__ == "__main__":
    {"six": six, "pairs": pairs}[sys.argv[1]](*sys.argv[2:])
