# ruff: noqa: E501
r"""Vacua that leave part of the hidden group unbroken: balance of the neutral moduli counted only among fields without charge under what is left (task relations-7).

nu of relations7_index.py counts every singlet.  If H is unbroken, singlets charged under H have no vev and must not be counted: here n_c = fields of class c killed by every unbroken generator and b_c = broken generators projected on them,
  nu_H = (n_0 - b_0) - (n_t - b_t).     An isolated vacuum with generic coefficients needs nu_H = 0.  The anomaly fixes nu mod 3, not nu_H: they differ by the singlets charged under H.
masses: with the U(1)s left, the largest number of pairs field-partner of total charge zero for each kind against the number needed, and the rank of the up couplings (as relations7_left.py).
Scan: characters of order 3 in the stored lists (184 contents with up to four pairs from K, 21 with up to three), sets that keep the light spectrum class by class.
Run: python FILE DEFS CACHE SCRATCH OUT.json FOUND.jsonl ...      (data/relations7_hidden.json)
"""

import json
import sys
from collections import Counter

import numpy as np
from relations3_hidden import dterms, load
from relations3_order9 import FAM, HU, Content, L, bar
from relations4_light import judge, left
from relations7_index import DIM, prepare, rank
from scipy.linalg import null_space
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching


def vev(ct, zero):
    at = {int(j): k for k, j in enumerate(ct.neu)}
    v = np.zeros(len(ct.neu), complex)
    for seed in range(12):
        b = dterms(ct, [at[j] for j in zero], seed=seed)
        if b[0] > 1e-20:
            return None
        a = np.abs(b[1])
        if not ((a > 3e-6) & (a < 2e-3)).any():
            break
    v[[at[j] for j in zero]] = np.where(a > 1e-3, b[1], 0) / a.max()
    return v


def neutral(ct, zero, tee, v):
    """nu and nu_H, dimension of H, and the unbroken charges as combinations of ct.charges."""
    gen = [np.diag(m) for m in ct.charges] + list(ct.steps)
    im = np.array([g @ v for g in gen]).T
    if not hasattr(ct, "dep"):                                                  # charges that are combinations of others
        a = np.array([g.ravel() for g in gen])
        ct.dep = len(gen) - int(np.linalg.matrix_rank(a.conj() @ a.T, tol=1e-9, hermitian=True))
    ker = null_space(im, rcond=1e-7)
    dim_h = ker.shape[1] - ct.dep
    left_ = [sum(x * g for x, g in zip(k, gen, strict=True)) for k in ker.T]
    neu, out = np.array([int(j) for j in ct.neu]), {}
    for w, s in (("0", zero), ("t", tee)):
        i = np.flatnonzero(np.isin(neu, s))
        p = null_space(np.vstack([u[:, i] for u in left_]), rcond=1e-7) if dim_h else np.eye(len(i))
        out[w] = p.shape[1], rank(p.conj().T @ im[i]), len(i), rank(im[i])
    n, t = out["0"], out["t"]
    return {"nu": n[2] - n[3] - t[2] + t[3], "nu_H": n[0] - n[1] - t[0] + t[1], "neutral n0, b0, nt, bt": [n[0], n[1], t[0], t[1]], "dim H": dim_h}


def masses(c, on, cl):
    """Kinds short of masses under the U(1)s that every field ON leaves unbroken."""
    ns = null_space(c.co[on][:, c.free].astype(float), rcond=1e-9)
    g = c.co[:, c.free] @ ns
    short = {}
    for t in c.kinds:
        if t == bar(t):
            continue
        a, b = ([i for i, x in enumerate(c.type) if x == y] for y in (t, bar(t)))
        n = 0
        if a and b:
            e = np.array([[int(np.abs(g[i] + g[j]).max(initial=0) < 1e-6 and (cl[i] + cl[j]) % 9 in (0, 3)) for j in b] for i in a])
            n = int((maximum_bipartite_matching(csr_matrix(e)) >= 0).sum())
        want = min(len(a), len(b)) - (t == L) - sum(x in (t, bar(t)) for x in c.ety) // 2
        if n < want:
            short[str(t)] = [n, want]
    q, u, h = ([i for i, x in enumerate(c.type) if x == y] for y in (FAM[0], FAM[1], HU))
    up = max(int((maximum_bipartite_matching(csr_matrix(np.array([[int(np.abs(g[i] + g[j] + g[k]).max(initial=0) < 1e-6) for j in u] for i in q]))) >= 0).sum()) for k in h)
    return {"unbroken U(1)": ns.shape[1], "short of masses": short, "up couplings, largest rank": up}


def main(defs, cache, tmp, out, *found):
    cs = {r["key"]: r for r in map(json.loads, open(cache))}
    tab, seen, rows, ready = Counter(), set(), [], {}
    for f in found:
        for h in map(json.loads, open(f)):
            key, c = h["key"], Content(cs[h["key"]])
            for z in h["found"]:
                x = np.array(z["x"])
                if not z["mu from K"] or z["allowed"] or (x % 3).any() or set(z["from K"]) - set(DIM):
                    continue
                cl = (c.co[:, c.free] @ x + 3 * c.s * c.co[:, c.tors[0]]) % 9
                zero, tee = ([i for i in c.neu if cl[i] == w] for w in (0, 3))
                if (key, *zero) in seen:
                    continue
                v, p = judge(left(c, x), z["classes Q u d L e Hu Hd"])
                p |= {k: n for k, n in z["from K"].items() if k[0] == "("}
                if v != "kept" or set(p) - set(DIM):
                    continue
                seen.add((key, *zero))
                if key not in ready:
                    ready = {key: prepare(load(defs, key, tmp))}
                ct, s = ready[key], json.dumps(p, sort_keys=True)
                v = vev(ct, zero)
                if v is None:
                    tab[s, "no D = 0"] += 1
                    continue
                o = neutral(ct, zero, tee, v)
                ok = (o["nu"] - o["dim H"] + 14 + round(2 * sum(DIM[a] * n for a, n in p.items()))) % 3 == 0
                tab[s, ("H left" if o["dim H"] else "H broken") + (", nu_H = 0" if not o["nu_H"] else "") + ("" if ok else ", rule fails")] += 1
                if not o["nu_H"]:
                    on = [int(j) for j, y in zip(ct.neu, v, strict=True) if abs(y) > 0]
                    rows.append({"key": key, "light pairs": p, "x": x.tolist()} | o | masses(c, on, cl))
                    print(rows[-1], flush=True)
        print(f, len(seen), flush=True)
    json.dump({"note": __doc__, "sets": [[*k, n] for k, n in sorted(tab.items())], "nu_H = 0": rows}, open(out, "w"), indent=0)
    for k, n in sorted(tab.items()):
        print(*k, n)


if __name__ == "__main__":
    main(*sys.argv[1:])
