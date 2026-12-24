# ruff: noqa: E501
"""Which symmetry keeps fields at zero in a vacuum of content 28, and to what order? (a2cubed-28-joint)

S = fields with a vev above CUT. 1. Residual group: G0 / <labels of S>, G0 the group of all selection labels modulo the Standard
Model torus (a2cubed_symmetries.py), with the class of W and of every field at zero; W or a term linear in the field i can be made
of S only if its class allows it. 2. Exact at any order: the least number of S fields that completes the term i S^n (or S^n) by the
integer labels, the finite rules and the H-momentum inequality; an integer programme without a bound on n. Infeasible means
forbidden to all orders. 3. The same for the terms i j S^n: which fields at zero get a mass.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE VACUA.json NAME [CUT] [next]    (next: the stored vacuum at the next degree)
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import a2cubed_vacua as av
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from z3xz6_labels import smith


def classes(s, on, off):
    """Orders of the cyclic factors of G0 / <S>, class of W, classes of the fields `off`."""
    k = s.co.shape[1]
    rel = [[int(x) for x in s.co[i]] for i in on] + [[int(d) * (a == b) for b in range(k)] for a, d in enumerate(s.div) if d]
    d, v = smith(rel)
    x = np.vstack([s.w, s.co[off]]).astype(object) @ v
    keep = [j for j, m in enumerate(d) if m != 1]
    x = np.array([[int(x[i, j]) % d[j] if d[j] else int(x[i, j]) for j in keep] for i in range(len(x))], dtype=object).reshape(len(off) + 1, len(keep))
    return [int(d[j]) for j in keep], x[0].tolist(), x[1:].tolist()


def least(m, on, extra, limit=60):
    """(status, least number of fields of S in a term with the fields `extra`): by labels, finite rules and H momentum."""
    n, free, tors, r = len(on), m.free, m.tors, m.r
    t = len(m.mods)
    e = list(extra)
    a = np.zeros((free.shape[1] + t, n + t))
    a[: free.shape[1], :n] = free[on].T
    a[free.shape[1]:, :n] = tors[on].T
    a[free.shape[1]:, n:] = -np.diag(m.mods)
    b = np.r_[-free[e].sum(0) if e else np.zeros(free.shape[1]), (m.wt - (tors[e].sum(0) if e else 0))]
    keep = np.abs(a).sum(1) > 0
    if (np.abs(b[~keep]) > 0).any():
        return "never", None, None
    con = [LinearConstraint(a[keep], b[keep], b[keep]), LinearConstraint(np.c_[r[on].T, np.zeros((3, t))], 6 - (r[e].sum(0) if e else np.zeros(3)), np.inf),
           LinearConstraint(np.r_[np.ones(n), np.zeros(t)][None], 3 - len(e), np.inf)]
    q = milp(np.r_[np.ones(n), np.zeros(t)], constraints=con, integrality=np.ones(n + t), bounds=Bounds(np.r_[np.zeros(n), np.full(t, -np.inf)], np.inf), options={"time_limit": limit})
    if q.status == 2:
        return "never", None, None
    if q.x is None:
        return "unknown", None, None
    return "exists" if q.status == 0 else "at most", int(round(q.x[:n].sum())), [int(on[i]) for i in range(n) for _ in range(round(q.x[i]))]


def main(path, name, cut=1e-9, nxt=""):
    t0, e = time.time(), av.Parity(3, 1)
    q = json.loads(Path(path).read_text())[name]
    if nxt:
        q = q["higher degree"][0]
    v = np.abs(np.array([complex(*z) for z in q["v"]]))
    on, off = np.flatnonzero(v > float(cut)), np.flatnonzero(v <= float(cut))
    ids = np.array(e.ids)
    m, s = e.m, e.s
    d, w, c = classes(s, ids[on].tolist(), ids[off].tolist())
    print(name, "on", len(on), "at zero", len(off), "| residual group: cyclic factors", d, "class of W", w, round(time.time() - t0), "s")
    print("classes of the fields at zero", dict(Counter(map(str, c))), flush=True)
    st, k, row = least(m, ids[on].tolist(), [])
    print("W made of S alone:", st, "least degree", k, flush=True)
    for i, x in zip(off, c, strict=True):
        st, k, row = least(m, ids[on].tolist(), [int(ids[i])])
        real = e.mo.present((), sorted([int(i), *[e.ids.index(j) for j in row]])) if row else None
        print("field", int(i), "class", x, "| i S^n:", st, "least n", k, "all exact rules:", real, "| linear by symmetry:", x == w, round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
