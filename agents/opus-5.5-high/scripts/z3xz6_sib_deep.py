"""Tests 2 (non-abelian part), 3 and 4 of z3xz6-siblings on the survivors of z3xz6_sib_flat.py.

Uses the exact rules of z3xz6_check_fields/orders/flat.py (branch local-z3xz6-check) through a
small adapter, so that any (model, hypercharge) can be asked for, not only A6 and B10.
2. Largest set of singlet components with D = 0 and no two components that differ by a root; exact
   rational |v|^2 > 0; what it leaves unbroken. If there is none: least |D|^2 over all vevs.
3. Rank of the allowed mass matrix of every type of pair with at most KMAX vevs of that set.
4. Least number of vevs in Q u H_u.
Run: PYTHONPATH=CHECK_SCRIPTS python FILE FLAT OUT [KMAX]
"""

import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_flat as fl
import z3xz6_check_orders as zo
import z3xz6_check_spectrum as z
import z3xz6_sib_flat as sf
import z3xz6_sib_spectra as sp

ROWS = dict(sp.rows())
FRAME = {}


def adapt():
    ct.frame = lambda name: FRAME[name]
    z.build = lambda name, kap, lift=0: sp.model(ROWS[name.split("|")[0]], kap, lift)


def register(r):
    """Name for the adapter; labels are (l1, l2, 2T, unit x Y)."""
    n, t, lift = r["model"]
    name = f"{n}|{t}{lift}|{r['kY']}|{r['frame']}|{r.get('index', 0)}"
    a, b, w = (np.array(c) / 2 for c in r["co"])
    FRAME[name] = a, b, w, np.array(r["Y"]) * r["charge unit"] / 6
    ct.CHOICE[name] = t, lift
    return name


def is_fractional(w, unit, orient):
    """Colour singlets made with this multiplet have fractional electric charge."""
    x = w[3] / unit - w[2] / 2 - orient * (w[0] - w[1]) / 3
    return abs(x - round(x)) > 1e-6


def left_over(x, idx):
    """(U(1)s left, hidden roots left, Standard Model roots left)."""
    m = x.q[idx].astype(float) @ np.kron(np.eye(4), z.C)
    keep = (np.abs(x.v @ m.T) < 1e-6).all(1)
    v = ct.embed(x.v)
    lab = np.abs(np.round(ct.labels(v, ct.frame(x.name)))).max(1) > 0
    rk = 14 - np.linalg.matrix_rank(m, tol=1e-6 * np.abs(m).max())
    rr = np.linalg.matrix_rank(v[keep], tol=1e-6)
    return int(rk - rr), int((keep & ~lab).sum()), int((keep & lab).sum())


def hidden_ok(x):
    """Every matter field has labels 0, +-1 under hidden roots (needed by zo.invariant)."""
    v = ct.embed(x.v)
    lab = np.abs(ct.labels(v, ct.frame(x.name))).max(1) > 0
    h = v[~lab]
    if not len(h):
        return True
    q = ct.embed(x.q)
    return bool(np.abs(2 * q @ h.T / (h**2).sum(1)).max() < 1.5)


def exact(x, idx):
    """The components of idx that can really be nonzero, and rational |v|^2 > 0
    with sum |v|^2 q = - Tr q, checked exactly."""
    q = [[int(a) for a in x.q[i]] for i in idx]
    t = [int(a) for a in x.t]
    _, piv = sf.rref([[sf.Fr(a) for a in r] for r in [*q, t]])
    ans, y = sf.largest([[r[k] for k in piv] for r in q], [-t[k] for k in piv])
    assert ans == "yes" and len(idx) - len(y) < 6, (ans, len(y), len(idx))
    keep = sorted(y)  # the mixed-integer program may add fields within its tolerance
    y, q, idx = [y[j] for j in keep], [q[j] for j in keep], [idx[j] for j in keep]
    assert min(y) > 0
    assert all(sum(a * r[c] for a, r in zip(y, q, strict=True)) == -t[c] for c in range(24))
    return idx, y


def top(x, idx, unit, o, kmax=2):
    ty, se = x.f.types(), zo.Search(x.f, idx, kmax)

    def w(*lab):
        lab = lab if o == -1 else (lab[1], lab[0], lab[2], lab[3])
        return tuple(int(a) for a in lab)

    # o = -1: Q in (1, 0); o = +1: Q in (0, 1)
    s = unit // 6
    a = ty.get(w(0, -1, 1, s), []) if o == -1 else ty.get((-1, 0, 1, s), [])
    b = ty.get((0, 1, 0, -4 * s), []) if o == -1 else ty.get((1, 0, 0, -4 * s), [])
    h = ty.get((0, 0, -1, 3 * s), [])
    n = Counter()
    for t in itertools.product(a, b, h):
        r = se.lowest(t)
        if r:
            n[r[0]] += 1
    return {"copies": [len(a), len(b), len(h)], "entries by k": dict(sorted(n.items()))}


def study(r, kmax):
    name, unit = register(r), r["charge unit"]
    x = fl.Flat(name)
    c = ct.total(ct.table(name, x.f.ch, -0.5))
    s = unit // 6
    o = -1 if c.get((1, 0, 1, s), 0) - c.get((0, 1, 1, -s), 0) == 3 else 1
    net = ct.net(c)
    q = (1, 0, 1, s) if o == -1 else (0, 1, 1, s)
    u, d = (
        ((0, 1, 0, -4 * s), (0, 1, 0, 2 * s)) if o == -1 else ((1, 0, 0, -4 * s), (1, 0, 0, 2 * s))
    )
    want = {q: 3, u: 3, d: 3, (0, 0, 1, -3 * s): 3, (0, 0, 0, 6 * s): 3}
    assert net == want, net
    out = {k: r[k] for k in ("model", "group", "levels", "kY", "charge unit", "frame", "Y", "co")}
    pairs = {}
    for w, k in c.items():
        if w < ct.bar(w) or w == (0, 0, 0, 0):
            continue
        p = min(k, c.get(ct.bar(w), 0))
        if w == ct.bar(w):
            p = k // 2 if w[2] % 2 else k
        if p:
            pairs[w] = p
    # one (L, Lbar) pair is the Higgs pair
    out["pairs"] = {str(w): p for w, p in sorted(pairs.items(), reverse=True)}
    out["fractional"] = [str(w) for w in pairs if is_fractional(w, unit, o)]
    out["extras"] = sum(pairs.values()) - 1
    out["singlets"] = len(x.s)
    out["hidden multiplets minuscule"] = hidden_ok(x)
    idx, msg = x.largest()
    if idx is None:
        out["D-flat"] = f"no set without root-related vevs ({msg})"
        return out, x
    idx, y = exact(x, idx)
    out["D-flat"] = "yes"
    out["fields in the set"] = len(idx)
    out["|v|^2 ratio min/max"] = float(min(y) / max(y))
    out["left (U(1)s, hidden roots, SM roots)"] = left_over(x, idx)
    rk = x.ranks(idx, kmax)
    out["ranks"] = {w: {"needed": a, "by k": b} for w, (a, b) in rk.items()}
    bad = [w for w in out["fractional"] if not rk[w][1] or max(rk[w][1].values()) < rk[w][0]]
    out["fractional without full rank"] = bad
    out["top"] = top(x, idx, unit, o)
    return out, x


def main(flat, out, kmax=4):
    adapt()
    rows = [json.loads(t) for t in open(flat, encoding="utf8")]
    seen = Counter()
    for r in rows:
        if r["result"] != "yes":
            continue
        k = (*r["model"], r["kY"], *r["frame"])
        r["index"] = seen[k]
        seen[k] += 1
        t0 = time.time()
        res, _ = study(r, int(kmax))
        res["index"] = r["index"]
        with open(out, "a", encoding="utf8") as f:
            f.write(json.dumps(res) + "\n")
        print(
            r["model"],
            r["group"],
            r["kY"],
            json.dumps(
                {
                    a: b
                    for a, b in res.items()
                    if a not in ("model", "group", "levels", "kY", "Y", "co", "frame")
                }
            ),
            round(time.time() - t0),
            "s",
            flush=True,
        )


if __name__ == "__main__":
    main(*sys.argv[1:])
