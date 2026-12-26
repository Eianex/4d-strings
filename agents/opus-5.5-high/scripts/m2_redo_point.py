# ruff: noqa: E501
"""The stored vacuum of 0D0A9B9832EE, character 41, with every exact zero and the known coefficients of degree 6 (task m2-redo, sections 3 and 4).

KNOWN: |mu| of the products of degree 6 that enter the F equations (m2_redo_six.py), in units of Lambda^3; r0 = 0.5053047433 is the degree 5 number of 551D40AD725A.
Coefficients above degree 4 that are not known are drawn: law A = the base (normal plus or minus 0.5 on the invariants), law C = modulus r (1.12 Lambda)^(k-3) / (symmetry factor) with
log r uniform between 1/8 and 1 (the range of the values known), random sign.
carry LABELS TERMS MAP OLDZEROS ZEROS LINE OUT.jsonl [LAW SEED SIGN7 SIGN9 SIGN6]   the stored point followed to the new W, then many digits
rank  LABELS TERMS MAP ZEROS OUT.jsonl LINE       rank of dF/dphi, and of dF/dphi with dF/da for the coefficients a that stay unknown, at that zero
Run in agents/opus-5.5-high: PYTHONPATH=../../src:scripts python scripts/FILE MODE ...
"""

import copy
import json
import math
import sys
import time
from collections import Counter

import numpy as np

GST, LAM = 1.12, 2.2352605321058
R0 = 0.5053047433
KNOWN = {(13, 26, 31, 52, 74, 77): R0 / 2, (9, 13, 46, 52, 74, 77): R0 / 2, (7, 13, 44, 52, 74, 77): 2 ** (-5 / 3) - R0 / 2, (6, 13, 46, 52, 73, 77): 2 ** (-5 / 3)}


def sym(f):
    return math.prod(math.factorial(n) for n in Counter(f).values())


def known(c, signs=None):
    """{product: coefficients on the invariants} of KNOWN; the relative signs inside a product follow from hidden gauge invariance."""
    out = {}
    for ids, r in KNOWN.items():
        fs = [f for f in products(c, ids) if c.vector(list(f)) is not None]
        t = np.array([c.vector(list(f)) for f in fs])
        fs, t = [f for f, v in zip(fs, t, strict=True) if np.abs(v).max() > 1e-9], t[np.abs(t).max(1) > 1e-9]
        size = GST**3 * r * LAM**3
        if ids[1] == 26:                                                       # two invariants: moduli 1, 1, 2 (units r0 / 2) and the sum of the three vanishes
            names = {" ".join(c.name[j] for j in f): i for i, f in enumerate(fs)}
            pick = ("13.0 26.2 31.0 52.1 74.0 77.1", "13.0 26.2 31.0 52.2 74.0 77.0", "13.0 26.2 31.1 52.1 74.0 77.0")
            i = [names[k] for k in pick]
            best = None
            for s in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                b = np.array([1, s[0], 2 * s[1]]) * size
                a, *_ = np.linalg.lstsq(t[i], b, rcond=1e-9)
                e = np.abs(t[i] @ a - b).max()
                best = min(best or (9, 0), (e, tuple(a)))
            assert best[0] < 1e-9
            a = np.array(best[1])
        else:
            a = np.linalg.lstsq(t[:1], [size], rcond=1e-9)[0]
            assert np.abs(np.abs(t @ a) - size).max() < 1e-9
        out[ids] = a * (signs or {}).get(ids, 1)
    return out


def products(c, ids):
    """Component monomials of a product of multiplets with zero charges, neutral components only."""
    import itertools

    ch = [[j for j in range(len(c.comp)) if c.comp[j][0] == i and c.type[j] == "1"] for i in ids]
    return sorted({tuple(sorted(f)) for f in itertools.product(*ch) if not c.p[list(f)].sum(0).any()})


def full(p, ex, xi, seed, law="A", signs=None, use=True):
    """Coefficients: exact to degree 4, KNOWN, zero by rule, the rest drawn (the numbers of the old draw are kept where nothing changed)."""
    import real_w_map as rm

    base = type(rm.realfull(_Tiny(p), xi, seed, ex, "A"))
    kn = known(p.c, signs) if use else {}

    class New(base):
        def coef(self, f):
            ids = tuple(sorted(self.c.comp[j][0] for j in f))
            if len(f) > 4 and ids not in self.r:
                n = len(f)
                z = base.coef(self, f)                                         # draws in the order of the base, zeros projected out
                if ids in kn:
                    self.r[ids] = kn[ids]
                elif law == "C" and ids in self.r:
                    r = self.r[ids]
                    top = max((abs(r @ v) * sym(g) for g in products(self.c, ids) if (v := self.c.vector(list(g))) is not None), default=0)
                    if top > 1e-9:
                        u = np.random.default_rng([seed, *ids]).uniform(-math.log(8), 0)
                        self.r[ids] = r / top * math.exp(u) * (GST * LAM) ** (n - 3)
                del z
            return base.coef(self, f)

    return New(p, xi, seed)


class _Tiny:
    """Enough of a Problem to get the class of real_w_map.realfull without evaluating W."""

    def __init__(self, p):
        self.__dict__ = {**p.__dict__, "ex": p.ex[:1]}


def carry(labels, terms, mapp, zold, znew, line, out, law="A", seed=None, *sg):
    import e62f_set_point as esp
    import m2_redo_w as mw
    import real_w_map as rm
    import real_w_point as rp
    import wide2_chosen as w

    t0 = time.time()
    p, exo = mw.setup(labels, terms, mapp, zold)
    c = p.c
    exn = rm.Exact(c, mapp, znew)
    r = [json.loads(s) for s in open("data/real_w_0D0A9B9832EE_carry.jsonl")][int(line)]
    sd = r["seed of the coefficients"] if seed in (None, "-") else int(seed)
    signs = {k: int(v) for k, v in zip(((7, 13, 44, 52, 74, 77), (9, 13, 46, 52, 74, 77), (6, 13, 46, 52, 73, 77)), sg, strict=False)}
    old, new = full(p, exo, w.XI, r["seed of the coefficients"], use=False), full(p, exn, w.XI, sd, law, signs)
    x0 = rp.start(r, 0, c, p.n)
    so, sn = w.System(old), w.System(new)
    ch = np.abs(new.co - old.co) > 1e-9
    res = {"line": int(line), "law": law, "seed": sd, "signs of the known products": [signs.get(k, 1) for k in KNOWN], "monomials changed": int(ch.sum()), "V of the stored point: old W, new W": [float(s.res(x0) @ s.res(x0)) for s in (so, sn)], "path": []}
    print(json.dumps(res), flush=True)
    x, t, h = x0.copy(), 0.0, 0.1
    while t < 1:
        u = min(1.0, t + h)
        ft = copy.copy(new)
        ft.co = (1 - u) * old.co + u * new.co
        s = w.System(ft).descend(x, True)
        if s is None or np.linalg.norm(s[0] - x) > 0.3 * np.linalg.norm(x):
            h /= 2
            if h < 1e-3:
                res["lost at"] = t
                break
            continue
        x, t, h = s[0], u, min(0.2, h * 1.5)
        res["path"].append([round(t, 4), float(s[1]), int((np.abs(x) > 0).sum()), float(np.linalg.norm(x - x0) / np.linalg.norm(x0))])
        print(res["path"][-1], f"{time.time() - t0:.0f} s", flush=True)
    m = rm.realmany(new, exn)
    w.exact_d(m)
    z, cert = w.certify_once(p, new, m, x, w.refine_mp)
    xc = np.array([complex(a) for a in z])
    res |= {**w.describe(p, sn, xc), **cert, "exactly the Standard Model group": bool(w.clean(p, xc)), "relative distance": float(np.linalg.norm(xc - x0) / np.linalg.norm(x0)),
            "switched off": [c.name[c.v[i]] for i in np.flatnonzero((np.abs(x0) > 0) & (np.abs(xc) == 0))], "switched on": [c.name[c.v[i]] for i in np.flatnonzero((np.abs(x0) == 0) & (np.abs(xc) > 0))],
            "x": {c.name[c.v[i]]: [str(z[i].real)[:75], str(z[i].imag)[:75]] for i in range(p.n) if z[i] != 0}, "seconds": round(time.time() - t0)}
    with open(out, "a") as f:
        f.write(json.dumps(res, default=float) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "x"}, default=float), flush=True)
    print({k: round(abs(complex(float(a), float(b))), 4) for k, (a, b) in res["x"].items()})


if __name__ == "__main__":
    {"carry": carry}[sys.argv[1]](*sys.argv[2:])
