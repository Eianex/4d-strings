# ruff: noqa: E501
r"""The zero of hidden_su3_follow.py at each degree: masses, Yukawas, proton, and the forces with m_S = m_3/2 of the hidden SU(3), for the unknown number c and with or without a constant W0 by hand (task hidden-su3).
Also the summary of all zeros of the walk.  Run: M13_SIZES=KEY python FILE LABELS.pkl FOLLOW.json OUT.json VEVS_IN_MASSES VEVS_IN_COUPLINGS WALK.json ...
"""

import json
import sys

import hidden_su3_zero as hz
import high_scale_higgs as hh
import numpy as np
from hidden_su3_condensate import meson
from m16_fit import Fit
from m16_point import B


def main(labels, follow, out, nm, ny, *walks):
    q = json.load(open(follow))
    f = Fit(labels, q, int(nm), int(ny), 0.5, 1e12)
    f.a_q = B["Q"]
    h = hz.Hidden(f, 0.5, 1.0)
    h.B, h.only, res = B, True, {k: q[k] for k in ("key", "set", "seed", "start", "on")} | {"zeros": [], "walk": []}
    arrays = [a for v in f.a.mass.values() for *_, a in v] + [a for _, a in f.a.tensors]
    base = [(a.i, a.c, a.e) for a in arrays]
    for d, s in [(q["degree"], q["at the zero"]), *((s["degree"], s) for s in q["then"])]:
        for a, b in zip(arrays, base, strict=True):
            a.i, a.c, a.e = b
        z = np.array(s["vevs"]) @ np.array([1, 1j])
        r = {"degree": d, "V": s["V"], "largest vev": s["largest"], "series": s["series"], "flat": s["flat"], "vevs": s["vevs"], "later masses": f.a.late(z), "hidden triplet masses": h.triplets(z).tolist(), "m_S from the condensate": {}}
        for hz.W0 in (False, True):
            for h.c in (0.01, 1.0, 10.0):
                e, x, m, p, err = h.best(z)
                tb = hh.tan_range(m)
                r["m_S from the condensate"][f"c = {h.c:g}, {'W0 by hand' if hz.W0 else 'no W0'}"] = {"miss": round(e, 2), "x": round(x, 2), "m_S": float(f"{m:.2g}"), "P": float(f"{p:.2g}"), "sqrt(<T Tbar>) / M_s": float(f"{meson(x, h.c, hz.W0):.2g}"), "tan beta": tb and [round(t, 1) for t in tb], "life / limit": [float(f"{10**v:.2g}") for v in h.soft(z, x)[1]]}
        o = r["m_S from the condensate"]["c = 1, no W0"]
        r["report"] = f.a.report(z, (3e3, 1e7, 1e9, o["m_S"]))
        res["zeros"].append(r)
        print(d, s["V"], r["m_S from the condensate"], r["report"], flush=True)
    for w in walks:
        k = json.load(open(w))
        res["walk"] += [{"seed": k["seed"], "start": p["start"], "miss": round(p["error of 1/alpha"], 2), "x": round(p["x"], 2), "m_S": float(f"{p['m_S']:.2g}"), "P": float(f"{p['P']:.2g}"), "log10 life / limit": p["log10 life / limit"], "miss with m_S chosen": p["forces with m_S free (chosen)"], "yukawas": p["report"]["yukawas"], "largest vev": round(p["report"]["largest vev"], 2)} for p in k["points"]]
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
