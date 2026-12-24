"""Vacuum programme of z3xz6_units.py for each choice of the light H_u that carries the top
(task z3xz6-yukawas). Same necessary conditions; one line for each H_u copy.

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE KEY WHICH COPIES KW KM NEED LIMIT
"""

import sys
import time

import numpy as np
import z3xz6_units as un
import z3xz6_vacua as vc


def main(key, which, copies, kw=10, km=10, need="D d=4;E e=6", limit=250):
    t0, (_, par) = time.time(), (c := vc.parities(key))
    e = vc.Even(c[0], par[int(which)], int(kw), 1)
    e.mo = vc.Monomials(e.m, (max(int(kw), int(km)) + 1) // 2, e.ids)
    p = un.Units(e, int(kw), int(km), "weak")
    base = len(p.rows)
    print(key, which, "rows", base, round(time.time() - t0), "s", flush=True)
    q = p.charge / 432
    for h in map(int, copies.split(",")):
        del p.rows[base:]
        p.top(h)
        while True:
            msg, r = p.solve(need, float(limit))
            print("H_u", h, msg[-30:], r and r[2:], round(time.time() - t0), "s", flush=True)
            if r is None:
                break
            sel = [p.names.index(u) for u in r[0]]
            _, s, vh = np.linalg.svd(q[sel])
            if (s > 1e-8).sum() == p.rank:
                print("  positions", p.positions(r[0]), flush=True)
                break
            null = vh[int((s > 1e-8).sum()):]                # a force is left: break it
            null = null[np.abs(q @ null.T).max(0) > 1e-8]
            off = [u for u, x in zip(p.names, q, strict=True) if np.abs(null @ x).max() > 1e-8]
            p.add([(p.var[u], 1) for u in off], 1, np.inf)


if __name__ == "__main__":
    main(*sys.argv[1:])
