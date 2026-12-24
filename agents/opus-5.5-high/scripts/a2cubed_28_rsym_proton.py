# ruff: noqa: E501
"""QQQL and u u d e of a vacuum of a2cubed_28_rsym_vacua.json, sorted by the number of top legs (a2cubed-28-rsym).

Up basis: Q and u rotated with the singular vectors of the Yukawa matrix of the cubic-top H_u, top first. Light d, e and L:
null vectors of the mass matrices. Exchange: all colour triplets with a mass; the massless ones are listed with their couplings.
Cubic moduli exact, the rest random (new draws on the saved vevs). Coefficients in 1/M_s, lower orders than KQ / KM vevs only.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE NAME [KM] [KQ] [DRAWS]
"""

import itertools
import json
import sys

import a2cubed_28_rsym_vacuum as va
import a2cubed_couplings as co
import a2cubed_orders as ao
import a2cubed_solve as so
import a2cubed_vacua as av
import numpy as np


def null(a):
    """(left, right) null vectors of a mass matrix, as columns."""
    u, s, w = np.linalg.svd(a)
    z = int((s > va.TINY).sum())
    return u[:, z:].conj(), w[z:].conj().T


def sort(t, axes):
    """{number of top legs: largest modulus} of a tensor whose `axes` are up-type indices with the top at 0."""
    a, n = np.abs(t), sum((np.indices(t.shape)[k] == 0).astype(int) for k in axes)
    return {f"{k} top": float(f"{a[n == k].max():.1e}") for k in range(len(axes))}


def main(name, km=7, kq=5, draws=3):
    d = json.loads((av.sy.ru.DATA / "a2cubed_28_rsym_vacua.json").read_text())[name]
    e = av.Parity(7, 1)
    m, km, kq = e.m, int(km), int(kq)
    e.odd, g, t, on = co.Odd(m.fl), m.sets(), m.t, d["A"]
    mo = ao.Monomials(m, (km + 1) // 2, [e.ids[i] for i in on])
    lm, lp = ([x for j, x in enumerate(g[s]) if j not in e.hd] for s in ("L-", "L+"))
    b = so.blocks(e)
    for n, z in enumerate(d["draws"]):
        v = np.array([complex(*x) for x in z["v"]])
        for seed in range(int(draws)):
            rng = np.random.default_rng(100 * n + seed)
            u, _, w = np.linalg.svd(so.matrix(e, mo, g["Q"], g["u"], v, rng, km, (121,)))
            q, r = u.conj(), w.conj().T
            md = so.matrix(e, mo, *b["D d"], v, rng, km)
            assert b["D d"][0] == g["D"] and b["D d"][1] == g["d"]
            d3, dl = null(md)
            el = null(so.matrix(e, mo, *b["E e"], v, rng, km))[1]
            ll = null(so.matrix(e, mo, *b["h l"], v, rng, km))[1]
            s = np.linalg.svd(md, compute_uv=False)
            inv = np.linalg.pinv(md, rcond=va.TINY / s[0])                          # d x D
            qqd = np.einsum("ijx,ip,jq->pqx", va.operator(e, mo, (t[1, -1, 1, 1], t[-1, 0, -1, 1], g["D"]), v, rng, kq), q, q)
            qld = np.einsum("kly,kr,la->ray", va.operator(e, mo, (t[0, 1, -1, 1], lp, g["d"]), v, rng, kq), q, ll)
            ued = np.einsum("ijx,ip,ja->pax", va.operator(e, mo, (g["u"], g["e"], g["D"]), v, rng, kq), r, el)
            udd = np.einsum("kly,kr,lb->rby", va.operator(e, mo, (g["u1"], g["d2"], g["d"]), v, rng, kq), r, dl)
            ex = np.einsum("pqx,yx,ray->pqra", qqd, inv, qld)
            dr = np.einsum("ijkl,ip,jq,kr,la->pqra", va.operator(e, mo, (t[0, 1, 1, 1], t[1, -1, 1, 1], t[-1, 0, -1, 1], lm), v, rng, min(kq, 5)), q, q, q, ll)
            xr = np.einsum("pax,yx,rby->prab", ued, inv, udd)
            print(name, "vevs", n, "seed", seed, "| QQQL exchange", sort(ex, (0, 1, 2)), "direct", sort(dr, (0, 1, 2)), "| uude exchange", sort(xr, (0, 1)),
                  "| massless D: QQD", f"{np.abs(qqd @ d3).max(initial=0):.0e}", "QLd", f"{np.abs(qld @ dl).max(initial=0):.0e}",
                  "ueD", f"{np.abs(ued @ d3).max(initial=0):.0e}", "udd", f"{np.abs(udd @ dl).max(initial=0):.0e}", flush=True)
            if seed == 0:
                for lab, a in (("QQQL", ex), ("uude", xr)):
                    k = np.argsort(-np.abs(a), axis=None)[:4]
                    print("    largest", lab, [(tuple(int(y) for y in np.unravel_index(j, a.shape)), f"{np.abs(a).flat[j]:.0e}") for j in k])


if __name__ == "__main__":
    main(*sys.argv[1:])
