# ruff: noqa: E501
"""Do the walks of a class end at stationary points of the whole energy with F or D different from zero?

Usage: chosen_review_nosusy.py TABLE SEED SECONDS OUT [K] [STEPS OF THE MINIMISER]

Same starts as b565_walk.scan (random points with D = 0 for the U(1), vevs below 0.5), same W (degree K, the
coefficients of b565_top_rule_walk with seed SEED). Instead of solving F = D = 0, the energy V = sum of squares of
the residuals of a2cubed_alist_walk.Pot.residual (F, D of the U(1) and the hidden invariants) is minimised by
least squares. Each end is put in one of four boxes: `zero` (V < 1e-26: a supersymmetric vacuum), `large` (a vev
above 0.6), `not converged` (gradient not small), `stationary` (gradient below 1e-7 of its natural size, V > 0).
For the stationary ones the second derivatives of V come from differences of the gradient; `minimum` means no
eigenvalue below -1e-6 of the largest. Only the neutral fields of the table enter: the masses of the charged
scalars at such a point are NOT computed here.
"""

import json
import sys
import time
from math import pi

import a2cubed_alist_walk as aw
import a2cubed_b8_walk as bw
import b565_top_rule_walk as tw
import numpy as np
from scipy.optimize import least_squares

MP = 2.4e18


def gradient(m, z, k):
    r, j = m.residual(z, k)
    return 2 * j.T @ r


def hessian(m, z, k, h=1e-6):
    n = len(z)
    out = np.zeros((n, n))
    for i in range(n):
        e = np.zeros(n)
        e[i] = h
        out[:, i] = (gradient(m, z + e, k) - gradient(m, z - e, k)) / 2 / h
    return (out + out.T) / 2


def main(table, seed, seconds, out, k=8, nfev=600):
    d, m, p = tw.setup(table, int(k))
    rng = np.random.default_rng(int(seed))
    m.draw(rng)
    t0, rows, n = time.time(), [], 0
    while time.time() - t0 < float(seconds):
        y = bw.flat_point(m.Q, m.xi, 0.01 * np.exp(rng.choice((1, 2, 3)) * rng.normal(size=m.n)))
        if y is None or y.max() > 0.25:
            continue
        n += 1
        v = np.sqrt(y) * np.exp(2j * pi * rng.random(m.n))
        s = least_squares(lambda z: m.residual(z, m.k)[0], np.r_[v.real, v.imag], jac=lambda z: m.residual(z, m.k)[1], method="trf", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=int(nfev))
        z = s.x
        r, j = m.residual(z, m.k)
        V, g, big = float(r @ r), float(np.abs(2 * j.T @ r).max()), float(np.abs(z[:m.n] + 1j * z[m.n:]).max())
        scale = 2 * np.sqrt(V) * float(np.abs(j).sum(1).max())
        row = {"V": V, "largest gradient": g, "over its natural size": g / max(scale, 1e-300), "largest vev": big,
               "fields on": int((np.abs(z[:m.n] + 1j * z[m.n:]) > 1e-6).sum()), "F part": float(r[:2 * m.n] @ r[:2 * m.n]), "D part": float(r[2 * m.n:] @ r[2 * m.n:])}
        row["box"] = "zero" if V < 1e-26 else "large" if big > 0.6 else "stationary" if row["over its natural size"] < 1e-7 else "not converged"
        if row["box"] == "stationary":
            w = np.linalg.eigvalsh(hessian(m, z, m.k))
            row |= {"least eigenvalue": float(w[0]), "largest": float(w[-1]), "negative directions": int((w < -1e-6 * w[-1]).sum()), "flat directions": int((np.abs(w) <= 1e-6 * w[-1]).sum()),
                    "minimum": bool(w[0] >= -1e-6 * w[-1]), "gravitino GeV": float(np.sqrt(V) * aw.MS**2 / np.sqrt(3) / MP), "sqrt(V) M_s / largest vev, GeV": float(np.sqrt(V) * aw.MS / big)}
        rows.append(row)
        print(n, row["box"], f"V {V:.1e} grad {row['over its natural size']:.0e} |v| {big:.2f} on {row['fields on']}", {a: (f"{b:.2e}" if isinstance(b, float) else b) for a, b in row.items() if a in ("least eigenvalue", "largest", "negative directions", "minimum", "gravitino GeV", "F part", "D part")}, flush=True)
    box = {}
    for r in rows:
        box[r["box"]] = box.get(r["box"], 0) + 1
    res = {"table": table, "class": d["line"], "seed": int(seed), "degree": m.k, "starts": n, "boxes": box, "minima with V > 0": sum(r.get("minimum", False) for r in rows), "rows": rows}
    print(res["boxes"], "minima with V > 0:", res["minima with V > 0"], flush=True)
    with open(out, "w", encoding="utf8") as h:
        h.write(json.dumps(res, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
