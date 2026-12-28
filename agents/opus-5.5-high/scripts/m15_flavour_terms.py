# ruff: noqa: E501
r"""Every product of the 51 vevs of class 0 that W allows in each entry that the light spectrum of M15 = 3D9BBDB6B447 needs (task m15-flavour).

Entries: the 28 equations F, the masses of all heavy pairs, the Yukawas, the couplings of the heavy d pairs, the masses N N of the 47 neutral fields of class theta, L N H_u and L L H_u H_u.
Rules: charges, sectors, right-moving momenta, half turn and hidden invariants (generic_count_rank.Terms).  Only products that are not a multiple of another one of the same entry are kept: a multiple is smaller
whenever every neutral product is below 1.  Products above the listed degree enter later, by columns (m15_flavour.py).
Run: python FILE LABELS.pkl OUT.pkl EXTRA      EXTRA: vevs added to the default number (0)
"""

import itertools
import pickle
import sys
import time

import m15_window as mw
import numpy as np
from generic_count_lib import inside

VEVS = {"F": 9, "mass": 9, "Y": 8, "T": 8, "NN": 8, "LNH": 8, "LLHH": 7, "XQQH": 7, "XbudH": 7}


def minimal(rows, n):
    """Exponents of the products that are not a multiple of another one (rows sorted by degree)."""
    keep = np.zeros((0, n), np.int8)
    for w in rows:
        e = np.bincount(np.asarray(w, int), minlength=n).astype(np.int8)
        if not len(keep) or not (keep <= e).all(1).any():
            keep = np.vstack([keep, e])
    return keep


def fields(p):
    """{tag: list of the names of the charged fields}"""
    nm, m, s, out = p.t.c.name, p.ct.m, mw.Matter.SETS, {}
    for i in p.rows if len(p.rows) == 28 else []:
        out["F", nm[i]] = [nm[i]]
    for b, (_, r, c) in mw.BLOCKS.items():
        for i, x in enumerate(r):
            for j, y in enumerate(c):
                out["mass", b, i, j] = [x, y]
    for kinds in mw.Matter.KINDS:
        for ix in np.ndindex(*(len(s[k]) for k in kinds)):
            f = [s[k][i] for k, i in zip(kinds, ix, strict=True)]
            if len(set(f)) == 3 and (kinds != ("Tb", "Q", "Q") or ix[1] < ix[2]):
                out["Y" if kinds[-1] in ("Hu", "Hd") else "T", *kinds, *ix] = f
    for i, j, k in itertools.product(range(3), range(3), range(2)):            # exchange of the extra Q pair: X Q Q H_d and Xb u d H_u
        if i < j:
            out["XQQH", i, j, k] = ["116.0", s["Q"][i], s["Q"][j], s["Hd"][k]]
    for i, j, k in itertools.product(range(3), range(4), range(3)):
        out["XbudH", i, j, k] = ["98.0", s["u"][i], s["d"][j], s["Hu"][k]]
    b = m.lattice(p.t.on)
    N = [nm[j] for j, t in enumerate(m.type) if t == "1" and not inside(b, m.x[j]) and not inside(b, m.t - m.x[j])]
    for i, j in itertools.combinations_with_replacement(range(len(N)), 2):
        out["NN", i, j] = [N[i], N[j]]
    for i, j, k in itertools.product(range(4), range(len(N)), range(3)):
        out["LNH", i, j, k] = [s["L"][i], N[j], s["Hu"][k]]
    for i, j in itertools.combinations_with_replacement(range(4), 2):
        for k, h in itertools.combinations_with_replacement(range(3), 2):
            out["LLHH", i, j, k, h] = [s["L"][i], s["L"][j], s["Hu"][k], s["Hu"][h]]
    return out, N


def main(labels, out, extra="0"):
    t0 = time.time()
    p = mw.zero51(labels, 7, 1)
    n, nm = p.t.n, p.t.c.name
    todo, N = fields(p)
    T, last = {}, None
    for tag, f in todo.items():
        rows = [w for d in range(VEVS[tag[0]] + int(extra) + 1) for w in p.t.rows([nm.index(x) for x in f], d)]
        T[tag] = f, minimal(rows, n)
        if tag[0] != last:
            last = tag[0]
            print(last, f"{time.time() - t0:.0f} s", flush=True)
    dress = set()
    for (f, _), tag in zip(T.values(), T, strict=True):                     # neutral products: quotients of two products of the same entry
        if tag[0] != "F":
            continue
        e = np.array([np.bincount(np.asarray(w, int), minlength=n) for d in range(VEVS["F"] + int(extra) + 1) for w in p.t.rows([nm.index(f[0])], d)])
        for a in T[tag][1]:
            dress |= {tuple(x) for x in (e - a)[(e >= a).all(1)] if x.any()}
    dress = minimal([np.repeat(np.arange(n), x) for x in sorted(dress, key=sum)], n)
    pickle.dump({"terms": T, "N": N, "vevs": [nm[j] for j in p.t.on], "dress": dress, "q": p.q, "d0": p.d0, "g": p.g}, open(out, "wb"))
    for k in VEVS:
        z = [len(e) for t, (_, e) in T.items() if t[0] == k]
        print(k, len(z), "entries", sum(z), "products", sum(x == 0 for x in z), "empty", max(z), "most", flush=True)
    print(len(dress), [(int(x.sum()), " ".join(nm[p.t.on[i]] for i in np.repeat(np.arange(n), x))) for x in dress], f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main(*sys.argv[1:])
