# ruff: noqa: E501
"""The programs of the wide search (e62f_set_rules.Content and those built on it) give one number per hidden invariant, but treat equal multiplets as commuting hidden vectors.
With two colourless weak doublets of ONE gauge multiplet that is wrong: the doublets are contracted with epsilon, so the hidden part must be ODD under their exchange (task sym-coefficients).

mixed  LABELS.pkl ...            the characters of each model where such pairs enter H L or L e H_d
points LABELS.pkl CHAR POINTS.jsonl K   the H L matrix by class at every stored vacuum, up to K vevs, as the programs had it and with the sign: generic rank and singular values (3 fillings)
even   LABELS.pkl K FIELDS       the same with every even field on at a general vev (the ceiling), for the matter parities with FIELDS even singlets
leptons LABELS.pkl CHAR K      L e H_d, the same
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE COMMAND ...
"""

import itertools
import json
import sys
from collections import Counter

import numpy as np
import sm_exchange as sx
from e62f_set_rules import Content

sx.OLD = True  # Content.vector as it was; the sign is in `signed` below (the programs themselves have it since task sign-fix)


def pair(c, f):
    """Positions in f of two weak doublets without colour that sit in one multiplet, or None."""
    w = [k for k, j in enumerate(f) if c.type[j] in ("L", "H")]
    return tuple(w) if len(w) == 2 and c.comp[f[w[0]]][0] == c.comp[f[w[1]]][0] else None


def signed(c, f):
    """Content.vector with the pair of doublets odd: sum over the orders of equal multiplets, minus when the two doublets are exchanged."""
    f = [int(j) for j in f]
    if pair(c, f) is None:
        return c.vector(f)
    a, b = (f[k] for k in pair(c, f))
    if a == b:
        return None
    fac = c.d["factors"]
    big = sorted((c.comp[j], j in (a, b)) for j in f if len(c.d["mult"][c.comp[j][0]]["high"]) > 1)
    lab = [c.d["mult"][i]["hid"] for (i, _), _ in big]
    ind = [tuple(int(y) for y in np.unravel_index(h, [len(fac[k]["irreps"][x][0]) for k, x in enumerate(z)])) for ((_, h), _), z in zip(big, lab, strict=True)]
    first = min((q for q in range(len(big)) if big[q][1]), key=lambda q: c.at[big[q][0]] != a)
    runs = [list(g) for _, g in itertools.groupby(range(len(big)), key=lambda q: big[q][0][0])]
    tot = 0
    for perm in itertools.product(*(itertools.permutations(r) for r in runs)):
        o, t = [q for r in perm for q in r], np.ones(1)
        two = [q for q in o if big[q][1]]
        for k in range(len(fac)):
            r = c.row(k, tuple(z[k] for z in lab), tuple(int(ind[q][k]) for q in o))
            if r is None:
                return None
            t = np.outer(t, r).ravel()
        tot = tot + (t if two[0] == first else -t)
    return tot


def entries(c, legs, k, on):
    """The terms legs x (at most k vevs of ON) by selection rules, before any hidden rule: [(vevs)]."""
    keep, c.exists = c.exists, lambda f: True
    out = [tuple(int(c.v[q]) for q in y) for n in range(k + 1) for y in c.terms(legs, n)]
    c.exists = keep
    return [y for y in out if set(y) <= on]


def matrix(c, rows, cols, extra, k, x, rng):
    """(matrix as the programs had it, matrix with the sign) for one filling, and the terms that only one of them has."""
    old, new, r = np.zeros((len(rows), len(cols)), complex), np.zeros((len(rows), len(cols)), complex), {}
    diff = Counter()
    for a, i in enumerate(rows):
        for b, j in enumerate(cols):
            for y in entries(c, (i, j, *extra), k, set(x)):
                f = [i, j, *extra, *y]
                ids = tuple(sorted(c.comp[q][0] for q in f))
                v = np.prod([x[q] for q in y]) if y else 1.0
                got = []
                for m, t in ((old, c.vector(f)), (new, signed(c, f))):
                    got.append(t is not None and np.abs(t).max(initial=0) > 1e-9)
                    if got[-1]:
                        if ids not in r:
                            r[ids] = rng.normal(size=200) + 1j * rng.normal(size=200)
                        m[a, b] += r[ids][: len(t)] @ t * v
                if got[0] != got[1]:
                    diff[c.name[i], c.name[j], "only without the sign" if got[0] else "only with the sign", len(y)] += 1
    return old, new, diff


def blocks(c, x, k, seeds=3):
    ph, res = c.char["phases"], {}
    p = c.mod
    for z in sorted({c.phase[j] for j in range(len(c.comp)) if c.type[j] == "L"}):
        cols = [j for j in range(len(c.comp)) if c.type[j] == "L" and c.phase[j] == z]
        rows = [j for j in range(len(c.comp)) if c.type[j] == "H" and (c.phase[j] + z) % p == 0]
        if not rows:
            continue
        s, d = [], {}
        for q in range(seeds):
            old, new, d = matrix(c, rows, cols, (), k, x, np.random.default_rng(q))
            s.append([np.linalg.svd(m, compute_uv=False) for m in (old, new)])
        res["H L, L of phase " + str(z) + (" (Higgs)" if z == ph["Hd"] else "")] = {
            "rows": [c.name[j] for j in rows], "columns": [c.name[j] for j in cols], "rank without, with the sign": [[int((q[i] > 1e-13 * q[i].max(initial=1e-300)).sum()) for q in s] for i in (0, 1)],
            "singular values without, with": [[f"{v:.2g}" for v in s[0][i]] for i in (0, 1)], "terms only in one": {" ".join(map(str, a)): n for a, n in sorted(d.items())}}
    return res


def mixed(*files):
    for file in files:
        c, out = Content(file, 0), Counter()
        for z in c.d["chars"]:
            ph, p, q = z["field"], int(z.get("order", 3)), z["phases"]
            two = [(a, b) for a, b in itertools.combinations(range(len(c.comp)), 2) if c.comp[a][0] == c.comp[b][0]]
            hl = tuple(f"{c.name[a]} {c.name[b]}" for a, b in two if {c.type[a], c.type[b]} == {"H", "L"} and (ph[a] + ph[b]) % p == 0)
            le = tuple(f"{c.name[a]} {c.name[b]}" for a, b in two if c.type[a] == c.type[b] == "L" and q["L"] != q["Hd"] and sorted((ph[a], ph[b])) == sorted((q["L"], q["Hd"])))
            out[bool(hl), bool(le)] += 1
        print(c.d["key"], "characters with a pair in (H L, L e H_d):", {str(k): v for k, v in out.items()}, flush=True)


def points(labels, char, file, k):
    c = Content(labels, int(char))
    for n, line in enumerate(open(file, encoding="utf8")):
        o = json.loads(line)
        if o["char"] != int(char):
            continue
        for m, z in enumerate(o["zeros"]):
            if "x" not in z:  # a start that gave no zero is stored without a position
                continue
            x = {c.name.index(a): complex(float(u), float(v)) for a, (u, v) in z["x"].items()}
            if set(x) <= set(c.v):
                print(json.dumps({"file": file.split("/")[-1], "line": n, "zero": m, "vevs": len(x), **blocks(c, x, int(k)), **lep(c, x, int(k))}), flush=True)


def lep(c, x, k):
    """L e for each H_d at the vevs x: generic rank as the programs had it and with the sign, with at most k - 1 vevs; only the H_d where a term changes."""
    q, res = c.char["phases"], {}
    of = lambda t, z: [j for j in range(len(c.comp)) if c.type[j] == t and c.phase[j] == z]  # noqa: E731
    rows, cols = of("L", q["L"]), of("e", q["e"])
    rk = lambda m: int((np.linalg.svd(m / max(np.abs(m).max(), 1e-300), compute_uv=False) > 1e-10).sum())  # noqa: E731
    for h in of("L", q["Hd"]) if q["L"] != q["Hd"] else ():
        old, new, d = matrix(c, rows, cols, (h,), k - 1, x, np.random.default_rng(1))
        if d:
            res[c.name[h]] = {"rank without, with": [rk(old), rk(new)], "terms only without, only with the sign": [sum(n for a, n in d.items() if "without" in a[2]), sum(n for a, n in d.items() if "only with the" in a[2])]}
    return {"L e H_d, by H_d with a change": res}


def even(labels, k, fields):
    """One matter parity of each kind (numbers of fields by type and phase) with FIELDS even singlets."""
    c, seen = Content(labels, 0), {}
    for n, z in enumerate(c.d["chars"]):
        if z["symmetry"] == "matter parity":
            q = tuple(sorted(Counter((t, z["field"][j]) for j, t in enumerate(c.type)).items()))
            if dict(q).get(("1", 0), 0) == int(fields):
                seen.setdefault(q, []).append(n)
    for group in seen.values():
        c = Content(labels, group[0])
        rng = np.random.default_rng(5)
        x = {j: complex(*rng.normal(size=2)) for j in c.v}
        print(json.dumps({"key": c.d["key"], "character": group[0], "of this kind": len(group), "even fields": len(x), "vevs up to": int(k), **blocks(c, x, int(k), 2)}), flush=True)


def leptons(labels, char, k):
    """L e H_d with every even field on at a general vev: rank of the L x e matrix for each H_d, as the programs had it and with the sign, and the terms that change."""
    c = Content(labels, int(char))
    q, rng = c.char["phases"], np.random.default_rng(5)
    x = {j: complex(*rng.normal(size=2)) for j in c.v}
    of = lambda t, z: [j for j in range(len(c.comp)) if c.type[j] == t and c.phase[j] == z]  # noqa: E731
    for h in of("L", q["Hd"]):
        rows, cols = of("L", q["L"]), of("e", q["e"])
        old, new, d = matrix(c, rows, cols, (h,), int(k), x, np.random.default_rng(1))
        rk = lambda m: int((np.linalg.svd(m / max(np.abs(m).max(), 1e-300), compute_uv=False) > 1e-10).sum())  # noqa: E731
        print(json.dumps({"key": c.d["key"], "character": int(char), "vevs up to": int(k), "H_d": c.name[h], "rank without, with": [rk(old), rk(new)], "of": [len(rows), len(cols)], "terms only without, only with the sign": [sum(n for a, n in d.items() if "without" in a[2]), sum(n for a, n in d.items() if "only with the" in a[2])]}), flush=True)


if __name__ == "__main__":
    {f.__name__: f for f in (mixed, points, even, leptons)}[sys.argv[1]](*sys.argv[2:])
