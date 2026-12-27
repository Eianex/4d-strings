# ruff: noqa: E501, E741
"""Can the flat directions of S1 decouple the light extra d from the cubic Q d L and u d d ? (task t3-proton)

In that class of d the pairs of W with one vev are d(220, 226) and d(379) with D(11, 33):  M = [[455, 463], [333, 396], [255, 250]] (numbers = singlets whose vevs enter).  Q d L and u d d with no vev
contain only d(226).  The massless combination has there the component eps = (455 * 250 - 463 * 255) / norm, coefficients of modulus one: it goes to zero with the vevs of 255 and 250.
Then all vevs together are made smaller at alpha = 1e-4 (factor `size`).
Continuation: the point S1 is solved again (all D, all F to degree 9) with these two vevs fixed to a fraction alpha of the first ones.
Run: python FILE OUT.json
"""

import json
import sys
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model
from t3_point_exact import Base, Equations, Stab
from t3_small_list import in_k

SMALL = (255, 250)


class Fixed(Equations):
    """Equations with some fields held at given values."""

    fix = ()

    def F(self, z):
        f, j = super().F(z)
        rows = np.zeros((len(self.fix), len(z)), complex)
        for r, (i, _) in enumerate(self.fix):
            rows[r, i] = 1 / self.scale
        return np.r_[f, [(z[i] - x) / self.scale for i, x in self.fix]], np.r_[j, rows]


def eps(z, at):
    """Component on 226 of the combination without mass from the one-vev terms."""
    a, b, c, d, e, f = (z[at[i]] for i in (455, 463, 333, 396, 255, 250))
    v = np.array([c * f - d * e, a * f - b * e, a * d - b * c])  # (220, 226, 379) up to signs
    return float(abs(v[1]) / np.linalg.norm(v))


if __name__ == "__main__":
    m = Model(km.DATA / "t3_vacuum_table.json.gz")
    v = json.loads((km.DATA / "t3_small_vacua.json").read_text())["S1"]
    base, stab, out = Base(m), Stab(m), []
    for mono, c in v["extra"]:
        base.t.add([tuple(u) for u in mono], np.array(c))
    S = sorted(map(int, v["point"]))
    z = np.array([complex(*map(float, v["point"][str(i)])) for i in S])
    at, xs = {i: a for a, i in enumerate(S)}, m.generates_w(S)[1]
    e, plain = Fixed(base, S, xs), Equations(base, S, xs)
    z0, n0 = {i: z[at[i]] for i in SMALL}, np.vdot(z, z).real
    print("eps at S1", eps(z, at), flush=True)
    steps = [(a, 1.0) for a in (1, 0.3, 0.1, 1e-2, 1e-3, 1e-4)] + [(1e-4, x) for x in (0.85, 0.7, 0.6, 0.5, 0.42, 0.35, 0.3, 0.25, 0.2, 0.15, 0.1)]
    last = 1.0
    for alpha, big in steps:
        z, last = z * big / last, big
        n = n0 * big**2
        e.scale = plain.scale = 1 / (n / len(S))
        e.fix = [(at[i], alpha * big * z0[i]) for i in SMALL]
        y, r = e.solve(z, n, e.scale, 200)
        q, a = plain.state(y)[0], np.abs(y)
        on = [i for i, x in zip(S, a, strict=True) if x > 1e-9 * a.max()]
        g = stab(S, y)
        others = sorted((float(x), i) for i, x in zip(S, a, strict=True) if i not in SMALL)[:3]
        out.append({"alpha": alpha, "size": big, "residual": r, "eps": eps(y, at), "need": q["need"], "rank": q["rank"], "smallest": q["smallest"], "on": len(on), "in K": bool(in_k(m, on)[0]), "left": g["left"], "smallest other vevs": others, "median": float(np.median(a)), "z": {str(i): [float(x.real), float(x.imag)] for i, x in zip(S, y, strict=True)}})
        print({k: x for k, x in out[-1].items() if k != "z"}, flush=True)
        if r > 1e-8:
            break
        z = y
    Path(sys.argv[1]).write_text(json.dumps(out, indent=1))
