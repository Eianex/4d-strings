"""Second count of the subsets of the 24 even fields that work through order 16 (claimed: 384).

Filters, in order: no term of W to order 12; top at order 2; all pairs heavy (terms to order 8,
generic ranks); two families of down quarks and leptons (order <= 6); D-flat with every vev on and
only hypercharge left; no F equation (order <= 9) with a single term; W of order 18.
Ranks are computed modulo a prime with random coefficients (the first code uses real numbers).
Rules: s5c_check_rules.allowed, "strict" or "classes".
Run: python FILE [--save | no-n2]   (no-n2: strict, without the N = 2 rule)
"""

import itertools
import json
import sys
from collections import Counter

import numpy as np
from s5c_check_exact import OUT, subset, table
from s5c_check_pairs import fields_of, flat, orient
from s5c_check_rules import D4, DATA, E24, SING, K, P, Q, R, allowed

E = np.array([SING[i] for i in E24])
PRIME = 2**31 - 1
W61 = np.random.default_rng(11).integers(-2**60, 2**60, 14)
HQ = (Q.astype(np.int64) * W61).sum(1)                              # linear modulo 2^64
N2 = "no-n2" not in sys.argv
HALVES = []
for _k in range(6):
    _c = np.array(list(itertools.combinations_with_replacement(range(24), _k)),
                  np.int8).reshape(-1 if _k else 1, _k)
    _h = HQ[E][_c].sum(1) if _k else np.zeros(1, np.int64)
    _o = np.argsort(_h, kind="stable")
    HALVES.append((_h[_o], _c[_o]))


def terms(off, d, strict):
    """Sorted tuples (positions in E24) of d vevs that complete ``off``."""
    (h1, c1), (h2, c2) = HALVES[d // 2], HALVES[d - d // 2]
    need = -h1 - HQ[list(off)].sum() if len(off) else -h1
    lo, hi = np.searchsorted(h2, need, "left"), np.searchsorted(h2, need, "right")
    out = set()
    for i in np.flatnonzero(hi > lo):
        for j in range(lo[i], hi[i]):
            out.add(tuple(sorted([*c1[i].tolist(), *c2[j].tolist()])))
    return [x for x in sorted(out) if allowed([*off, *(int(E[j]) for j in x)], strict, N2)]


def moduli(f):
    """True if the term needs an odd number of plane-3 moduli."""
    p = -P[f].sum(0)[2:] // 6
    height = round(float((p @ np.linalg.inv(D4)).sum()))
    n1, n3 = (-6 - R[f, 0].sum()) // 6, (-6 - R[f, 2].sum()) // 6
    return (height - n1 - 3 * n3) % 6 != 0


def supports(off, top, strict):
    out = []
    for d in range(max(0, 3 - len(off)), top + 1):
        for x in terms(off, d, strict):
            b = sum(1 << j for j in set(x))
            if not any(k & b == k for k in out):
                out.append(b)
    if len(off) == 2 and not out:
        out = []
    return out


def rank(m):
    """Ranks modulo PRIME of a stack of matrices."""
    m = m.astype(np.int64) % PRIME
    n, r, c = m.shape
    out, idx = np.zeros(n, int), np.arange(n)
    for j in range(c):
        mask = (np.arange(r)[None] >= out[:, None]) & (m[:, :, j] != 0)
        has = mask.any(1)
        if not has.any():
            continue
        i, piv = idx[has], mask[has].argmax(1)
        to = out[has]
        a, b = m[i, piv].copy(), m[i, to].copy()
        m[i, to], m[i, piv] = a, b
        inv = np.array([pow(int(x), -1, PRIME) for x in a[:, j]], np.int64)
        a = a * inv[:, None] % PRIME
        for t in range(r):
            k = np.where(t > to, m[i, t, j], 0)
            m[i, t] = (m[i, t] - k[:, None] * a) % PRIME
        out[has] += 1
    return out


def matrix(rows, cols, tab, idx, rng):
    m = np.zeros((len(idx), len(rows), len(cols)), np.int64)
    for (i, x), (j, y) in itertools.product(enumerate(rows), enumerate(cols)):
        for b in tab[x, y]:
            m[:, i, j] += rng.integers(1, PRIME) * ((idx & b) == b)
        m[:, i, j] %= PRIME
    return m


def nullvectors(m, n):
    """n null vectors (columns side) of each matrix with full row rank, modulo PRIME."""
    out = np.zeros((len(m), n, m.shape[2]), np.int64)
    for s, a in enumerate(m.tolist()):
        piv, rows = [], [r[:] for r in a]
        for c in range(m.shape[2]):
            i = next((i for i in range(len(piv), len(rows)) if rows[i][c] % PRIME), None)
            if i is None:
                continue
            j = len(piv)
            rows[i], rows[j] = rows[j], rows[i]
            k = pow(rows[j][c], -1, PRIME)
            rows[j] = [x * k % PRIME for x in rows[j]]
            for t in range(len(rows)):
                if t != j and rows[t][c]:
                    k = rows[t][c]
                    rows[t] = [(x - k * y) % PRIME for x, y in zip(rows[t], rows[j], strict=True)]
            piv.append(c)
        free = [c for c in range(m.shape[2]) if c not in piv]
        for t, c in enumerate(free[:n]):
            out[s, t, c] = 1
            for j, p in enumerate(piv):
                out[s, t, p] = -rows[j][c] % PRIME
    return out


def times(a, b):
    """Batched matrix product modulo PRIME."""
    out = np.zeros((a.shape[0], a.shape[1], b.shape[2]), np.int64)
    for k in range(a.shape[2]):
        out = (out + a[:, :, k, None] * b[:, None, k, :] % PRIME) % PRIME
    return out


def census(strict):
    rng, steps = np.random.default_rng(5), {}
    role = next(r for w3, y in orient() for r in [fields_of(y, w3)]
                if [len(r[k]) for k in "Que"] == [3, 3, 3])
    blocks = json.loads((DATA / "s5c_check_pairs.json").read_text())["blocks"]
    hu = next(i for i in role["H"] if K[i] == 2)                    # the light H_u and its partner
    hm = next(i for i in role["Hm"] if K[i] == 2)
    blocks[2][0] = [i for i in blocks[2][0] if i != hu]
    idx = np.flatnonzero(~table([b for d in range(3, 9) for x in terms((), d, strict)
                                 for b in [sum(1 << j for j in set(x))]]))
    # orders 9-12 have none: the minimal supports of s5c_check_exact.json have order 4, 5, 18, 20
    steps["no W to order 12"] = len(idx)
    print(steps, flush=True)
    top = {(q, u): [sum(1 << j for j in set(x)) for x in terms((q, u, hm), 2, strict)]
           for q in role["Q"] for u in role["u"]}
    assert not any(terms((q, u, hm), d, strict) for q in role["Q"] for u in role["u"]
                   for d in (0, 1))
    ok = np.zeros(len(idx), bool)
    for v in top.values():
        for b in v:
            ok |= (idx & b) == b
    idx = idx[ok]
    steps["top at order 2"] = len(idx)
    print(steps, flush=True)
    names, tabs = ("D even", "D odd", "H even", "H odd"), []
    for name, (a, c) in zip(names, blocks, strict=True):
        tab = {(x, y): supports((x, y), 8, strict) for x in a for y in c}
        tabs.append(tab)
        keep = np.concatenate([rank(matrix(a, c, tab, z, rng)) == len(a)
                               for z in np.array_split(idx, len(idx) // 200000 + 1)])
        idx = idx[keep]
        steps[f"{name} heavy"] = len(idx)
        print(steps, flush=True)
    m = [matrix(a, c, t, idx, rng) for (a, c), t in zip(blocks, tabs, strict=True)]
    hd = nullvectors(m[2], 1)[:, 0]
    r = []
    down = {tuple(P[i]) + tuple(Q[i]): i for i in range(len(Q))}
    weak = np.array(json.loads((DATA / "e6_v21_fields.json").read_text())["weak root"])
    weak = weak.reshape(-1, 14)[0]

    def twin(i):
        """The other weak component."""
        for s in (1, -1):
            if (k := tuple(P[i]) + tuple(Q[i] + s * weak)) in down:
                return down[k]
        raise AssertionError(i)
    for rows, cols, up in ((role["Q"], blocks[1][1], False), (role["e"], blocks[3][1], True)):
        y = np.zeros((len(idx), 3, len(cols)), np.int64)
        for k, h in enumerate(blocks[2][1]):
            tab = {(a, c): supports((a, twin(c) if up else c, h), 6, strict)
                   for a in rows for c in cols}
            y = (y + hd[:, k, None, None] * matrix(rows, cols, tab, idx, rng)) % PRIME
        null = nullvectors(m[1] if not up else m[3], 3)
        r.append(rank(times(y, null.transpose(0, 2, 1))))
    r = np.array(r).T
    keep = (r >= 2).all(1)
    idx, r = idx[keep], r[keep]
    steps["two families of down quarks and leptons"] = len(idx)
    print(steps, flush=True)
    f = {}
    for i in range(24):
        f[i] = [(sum(1 << j for j in set(x)), moduli([int(E[i]), *(int(E[j]) for j in x)]), x)
                for d in range(2, 10) for x in terms((int(E[i]),), d, strict)]
    out, lone = [], []
    for b, rk in zip(idx.tolist(), r.tolist(), strict=True):
        eq = [[(o, x) for k, o, x in f[i] if k & b == k] for i in range(24)]
        if any(len(e) == 1 and not e[0][0] for e in eq):
            continue
        on = [E24[j] for j in subset(b)]
        g, n = flat(on)
        if g != on or n < 8:
            continue
        (lone if any(len(e) == 1 for e in eq) else out).append([on, rk, [
            [E24[i], sorted({len(x) for _, x in e})] for i, e in enumerate(eq) if e]])
    steps["no F equation with one term, D-flat, only hypercharge"] = len(out) + len(lone)
    steps["the same with no single term even at special moduli"] = len(out)
    return steps, out


def main(save):
    old, res = json.loads(OUT.read_text()), {}
    for strict in (True, False) if N2 else (True,):
        steps, out = census(strict)
        t = [(sum(1 << E24.index(i) for i in set(x)), len(x)) for x in old[
            "strict, N=2 rule" if strict else "classes, N=2 rule"]["terms"]]
        first = Counter()
        for on, *_ in out:
            b = sum(1 << E24.index(i) for i in on)
            first[min((n for k, n in t if k & b == k), default=None)] += 1
        res["strict" if strict else "classes"] = {
            "steps": steps, "first order of W": {str(k): n for k, n in first.items()},
            "ranks down, lepton": {str(k): n for k, n in Counter(tuple(x[1]) for x in out).items()},
            "F equations [field, orders]": sorted({json.dumps(x[2]) for x in out}),
            "supports": [x[0] for x in out]}
        print({k: v for k, v in res["strict" if strict else "classes"].items() if k != "supports"},
              flush=True)
        if save:
            (DATA / "s5c_check_census.json").write_text(json.dumps(res) + "\n")


if __name__ == "__main__":
    main("--save" in sys.argv)
