# ruff: noqa: E501
r"""D = 0 against the cubic F equations for every class of proton Z3 of a stored content, with whole numbers only (task z3-contents, steps 1 and 2).

Vevs: the neutral components that the Z3 leaves invariant.  Two exact answers:
  point        a support where no derivative of a cubic term is on (so F = 0 at that degree for every value of the coefficients), no two components of one multiplet differ by a hidden root (so D = 0 holds for the
               root generators too) and fractions p > 0 with sum p q = - trace (checked with whole numbers).  A search finds it, the check does not depend on the search;
  certificate  a tree: at each node a set of fields allowed on.  Leaf: whole numbers y with y.q >= 0 on the set and y.trace > 0, so D = 0 is impossible.  Branch: an F_j with exactly one product on it, one factor
               has to be off; the branches cover every case.  Two or more products in one F_j may cancel, so they are never used.
`forced` is the short form of the reason: the fields that every point with D = 0 has on, the fields that their cubics switch off, and so on until an F_j has one product of forced fields.
Run: python FILE OUT.json LABELS.pkl ...
"""

import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from generic_count_lib import Model
from generic_count_sets import Count
from m13_nogo import certificate, cubics, feeds, flat
from scipy.optimize import Bounds, LinearConstraint, milp


def charges(ct):
    """Whole numbers: charges of the neutral components and the right side of sum p q = d."""
    t = np.array(ct.m.c.d["trace"], float)
    assert np.abs(t - np.rint(t)).max() < 1e-6
    return ct.m.c.q[ct.neu].astype(np.int64), -np.rint(t).astype(np.int64)


def rootpairs(ct, pos):
    """Pairs of components whose charges differ by a neutral hidden root, in one multiplet."""
    c, r = ct.m.c, {tuple(int(v) for v in x["r"]) for x in ct.m.roots}
    out = []
    for a, i in enumerate(pos):
        for j in pos[a + 1 :]:
            x, y = ct.neu[i], ct.neu[j]
            if c.comp[x][0] == c.comp[y][0] and tuple(int(v) for v in c.q[x] - c.q[y]) in r:
                out.append((i, j))
    return out


def exact(q, d, on):
    """Fractions p > 0 with sum p q = d on a subset of ON, or None."""
    p = flat(q[on].astype(float), d.astype(float))
    if p is None:
        return None
    s = [i for i, v in zip(on, p, strict=True) if v > 1e-9]
    a = [[Fraction(int(q[i][k])) for i in s] + [Fraction(int(d[k]))] for k in range(q.shape[1])]
    r = 0
    for c in range(len(s)):
        i = next((i for i in range(r, len(a)) if a[i][c]), None)
        if i is None:
            return None
        a[r], a[i] = a[i], a[r]
        a[r] = [v / a[r][c] for v in a[r]]
        a = [[u - row[c] * v for u, v in zip(row, a[r], strict=True)] if k != r and row[c] else row for k, row in enumerate(a)]
        r += 1
    if any(row[-1] for row in a[r:]) or any(a[k][-1] <= 0 for k in range(r)):
        return None
    return {s[k]: a[k][-1] for k in range(r)}


def point(q, d, pos, w, pairs, seconds=60):
    """Support without any product in a cubic F and without root pairs, and its exact p."""
    n, at, rows = len(pos), {i: k for k, i in enumerate(pos)}, []
    no = {t for v in feeds(w).values() for t in v} | {tuple(sorted(x)) for x in pairs}
    scale = 50 * (float(np.abs(d).max()) or 1.0)
    for s in no:
        rows.append(([(at[i], 1) for i in s], -np.inf, len(s) - 1))
    rows += [([(n + k, 1), (k, -1)], -np.inf, 0) for k in range(n)]
    for c, r in zip(q[pos].T, d, strict=True):
        if c.any() or r:
            rows.append(([(n + k, float(v)) for k, v in enumerate(c) if v] or [(n, 0)], r / scale, r / scale))
    R, C, V = zip(*((k, v, x) for k, (it, _, _) in enumerate(rows) for v, x in it), strict=True)
    a = sp.csr_matrix((V, (R, C)), shape=(len(rows), 2 * n))
    s = milp(np.r_[np.ones(n), np.zeros(n)], constraints=LinearConstraint(a, [r[1] for r in rows], [r[2] for r in rows]), integrality=np.r_[np.ones(n), np.zeros(n)], bounds=Bounds(0, 1), options={"time_limit": seconds})
    if s.x is None:
        return "none" if s.status == 2 else "time", None
    p = exact(q, d, [pos[k] for k in range(n) if s.x[k] > 0.5])
    if p is None:
        return "not exact", None
    assert not any(set(t) <= set(p) for t in no) and all(v > 0 for v in p.values())
    assert all(sum(v * int(q[i][k]) for i, v in p.items()) == int(d[k]) for k in range(q.shape[1]))
    return "point", p


def tree(q, d, pos, w, most=20000):
    """[(removed fields, y)] that excludes every support, or a support with D = 0 and no F_j with one product."""
    f, out, seen, todo = feeds(w), [], set(), [frozenset(pos)]
    while todo:
        s = todo.pop()
        if s in seen or any(all(int(v) >= 0 for v in q[sorted(s)].astype(object) @ y) for _, y in out):
            continue
        seen.add(s)
        if len(seen) > most:
            return "too large", None
        if flat(q[sorted(s)].astype(float), d.astype(float)) is None:
            y = certificate(q[sorted(s)], d)
            assert y is not None, "no whole-number certificate"
            out.append((sorted(set(pos) - s), np.array(y, dtype=object)))
            continue
        bad = [next(t for t in v if set(t) <= s) for v in f.values() if sum(set(t) <= s for t in v) == 1]
        if not bad:
            return "balanced", sorted(s)
        todo += [s - {i} for i in set(min(bad, key=len))]
    return "certificate", out


def forced(q, d, pos, w):
    """Steps of the short reason: (fields that must be on, with y; fields switched off by them), and how it ends: ("F", product of forced fields alone in an F_j), ("D", y: nothing left can give D = 0) or None."""
    f, s, on, steps = feeds(w), set(pos), set(), []
    while True:
        if flat(q[sorted(s)].astype(float), d.astype(float)) is None:
            return steps, ("D", certificate(q[sorted(s)], d))
        new = []
        for i in sorted(s - on):
            r = sorted(s - {i})
            if flat(q[r].astype(float), d.astype(float)) is None:
                new.append((i, certificate(q[r], d)))
        on |= {i for i, _ in new}
        off = set()
        for v in f.values():
            live = [t for t in v if set(t) <= s]
            if len(live) == 1:
                rest = set(live[0]) - on
                if not rest:
                    return [*steps, (new, [])], ("F", live[0])
                if len(rest) == 1:
                    off |= rest
        steps.append((new, sorted(off)))
        if not off:
            return steps, None
        s -= off


def study(path, every=("B+L-2Y", "baryon triality"), seconds=60):
    base = Count(Model(path, 0))
    q, d = charges(base)
    ch, nm, memo, rows = base.m.d["chars"], [base.m.c.name[j] for j in base.neu], {}, []
    for k, z in enumerate(base.m.d["classes"]):
        if z["order"] != 3 or z["symmetry"] not in every or (z["symmetry"] == "B+L-2Y" and z["net N"] != 3):
            continue
        ph = ch[z["first"]]["field"]
        pos = [i for i, j in enumerate(base.neu) if ph[j] == 0]
        key = tuple(pos)
        if key not in memo:
            r = memo[key] = {"invariant": len(pos)}
            if flat(q[pos].astype(float), d.astype(float)) is None:
                r |= {"answer": "D alone", "y": certificate(q[pos], d)}
            else:
                w = cubics(base, pos)
                r["cubics"] = [[nm[i] for i in t] for t in w]
                r["strict"], p = point(q, d, pos, w, rootpairs(base, pos), seconds)
                if p:
                    r |= {"answer": "point", "p": {nm[i]: str(v) for i, v in p.items()}}
                else:
                    r["answer"], on = tree(q, d, pos, w)
                    if r["answer"] == "certificate":
                        r["tree"] = [{"off": [nm[i] for i in o], "y": [int(v) for v in y]} for o, y in on]
                    elif on:
                        r["on"] = [nm[i] for i in on]
                step, last = forced(q, d, pos, w)
                r["forced"] = [{"on": {nm[i]: y for i, y in a}, "off": [nm[i] for i in b]} for a, b in step]
                r["contradiction"] = last and ([nm[i] for i in last[1]] if last[0] == "F" else {"y": last[1]})
        rows.append({"class": k, "symmetry": z["symmetry"], "net N": z["net N"], "characters": z["characters"], **memo[key]})
    return base.m.d["key"], rows


def main(out, *labels):
    p = Path(out)
    res = json.loads(p.read_text()) if p.exists() else {}
    for f in labels:
        t0 = time.time()
        rows = study(f)[1]
        res[Path(f).stem] = rows
        tab = {}
        for r in rows:
            k = (r["symmetry"][:3], r["invariant"], len(r.get("cubics", [])), r["answer"], r.get("strict"), len(r.get("tree", [])), sum(len(s["on"]) for s in r.get("forced", [])), bool(r.get("contradiction")))
            tab[k] = tab.get(k, 0) + 1
        print(Path(f).stem, f"{time.time() - t0:.0f} s", "(symmetry, invariant, cubics, answer, strict, leaves, forced fields, short reason): classes")
        for k, v in tab.items():
            print("   ", k, v, flush=True)
        p.write_text(json.dumps(res, indent=0))


if __name__ == "__main__":
    main(*sys.argv[1:])
