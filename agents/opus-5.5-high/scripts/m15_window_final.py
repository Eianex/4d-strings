# ruff: noqa: E501
r"""The points of m15_window_branch.py judged: every demand at the same point (task m15-window).

W at small vevs: terms added until none within a factor e^NEAR of the largest of its equation or mass is missing; then 70 digits (V < 1e-50), rank and dimension of the family of zeros, light spectrum, forces, proton by the
d pairs and by the extra Q pair (m15_physics_sizes.one with three charged fields measured with the corrected power of 2.5, R8625 corrected by d-couplings), neutrinos (m15_physics_light), demands met and not met.
Run: python FILE LABELS.pkl OUT.json SEED DEG NEAR IN.pkl:ROOF [IN.pkl:ROOF ...]     (M15_X as in the walk)
"""

import json
import pickle
import sys
import time

import m15_window as mw  # before the others: it keeps the exact table  # isort: skip
import d_couplings_m15 as dc
import m15_physics_light as pl
import m15_physics_sizes as sx
import m15_window_branch as br
import mpmath as mp
import numpy as np


def rank(p, y):
    s = np.linalg.svd(p.every(y)[1], compute_uv=False)
    return int((s > br.RANK * s[0]).sum()), float(f"{s[s > br.RANK * s[0]].min() / s[0]:.1e}")


def judge(labels, b, y, name, seed, draws=5):
    J, n, nm = b.J, b.n, b.T.nm
    V, z = br.sharp(J.p, y)
    r, least = rank(J.p, z)
    miss, x, ms = J.fit(z)
    f = J.matter.all(z)
    o = {"point": name, "coefficients": seed, "equations F": J.p.ne, "terms of F": len(J.p.k), "highest degree": int(J.p.k.max()), "V": mp.nstr(V, 3), "conditions independent": r, "least of them": least}
    o |= {"real directions left": 2 * n - r, "forces: miss, x, m_S": [float(f"{v:.3g}") for v in (miss, x, ms)], "miss at m_S": {f"{m:.0e}": float(f"{mw.balance(mw.logs(J.mass, z), m)[2]:.2f}") for m in (3e3, 1e4, 1e6, 1e8, 1e9)}}
    rep = J.report(z)
    o |= {k: rep[k] for k in ("up", "down", "lepton", "years / limit", "X L d", "window, GeV", "logs")}
    o["CKM"] = np.round(f["CKM"], 3).tolist()
    o["pairs, GeV"] = {k: [float(f"{np.exp(-v) * mw.MS:.1e}") for v in w] for k, w in rep["logs"].items()}
    o["dressings"] = float(np.exp(J.excess(z)[4 if J.top else 3] / -5) * J.dress_max) if J.dress is not None else None
    q = dc.Exact.__new__(dc.Exact)
    dc.Exact.__init__(q, labels, nm, z[:n], "power", {"cubics": [], "quartics": []})
    rows = [sx.one(q, s, x, ms) for s in range(draws)]
    o["extra Q pair at m_S"] = {k: [float(f"{v:.1e}") for v in np.median([np.atleast_1d(w[k]) for w in rows], 0)] for k in ("years, p to nu K, nu pi", "life of the scalar X, s")}
    p = sx.Point(labels, nm, z[:n])
    nu = pl.neutrinos(p, pl.neutral(p)[1], draws, mw.MS)
    o["neutrinos, eV, median"] = [float(f"{v:.1e}") for v in np.median([w["seesaw, eV"] for w in nu], 0)]
    o["vevs"] = {k: [float(a), float(c)] for k, a, c in zip(nm, z[:n], z[n:], strict=True)}
    return o, z


def main(labels, out, seed, degree, near, *files):
    t0, res = time.time(), []
    for f in files:
        f, roof = f.split(":")
        for y, rec, *w in pickle.load(open(f, "rb")):
            b = br.Branch(labels, int(degree), int(seed), 1e6, float(roof), 9.0, True)
            b.J.free = (1e4, 1e9)
            b.deep = w[-1] is not False
            if not b.deep:
                b.J.dress = None
            b.load(rec)
            y = b.settle(y)
            a = 0
            while y is not None and b.deep and sum(a := b.renew(y, float(near))) and time.time() - t0 < 2000:
                print("  terms", a, f"{time.time() - t0:.0f} s", flush=True)
                y = b.J.p.newton(y)
            if y is None:
                print(f, "lost", a)
                res.append({"point": f, "lost": True})
                continue
            o, z = judge(labels, b, y, f.split("/")[-1], int(seed))
            o["last two degrees, share"] = float(f"{np.exp(b.J.control(z)[0]):.1e}")
            res.append(o)
            print({k: v for k, v in o.items() if k != "vevs"}, f"{time.time() - t0:.0f} s", flush=True)
            json.dump({"key": "3D9BBDB6B447", "x of the sizes": mw.XST, "points": res}, open(out, "w"), indent=0)
            pickle.dump((z, b.rec), open(f + ".end", "wb"))


if __name__ == "__main__":
    main(*sys.argv[1:])
