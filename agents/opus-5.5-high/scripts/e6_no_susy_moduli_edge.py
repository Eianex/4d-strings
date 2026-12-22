"""The rational point of models 607, 610 and 42 lies on the edge of a tachyonic region.

In the sector h the scalars have p_L^2 = 2, p_R^2 = 1, r = 0 and m^2 proportional to p_R^2 - 1.
The torus moduli are the boosts that mix the 8 left and 2 right directions where theta = -1 (the
block of plane 3). To first order such a boost eps changes p_R^2 by 2 p_L.eps.p_R, with the
projections of p on the block. If the tensors p_L x p_R of all these vectors add up to zero and
span the 16 dimensions, every nonzero eps lowers p_R^2 for some vector: a tachyon. Each orbit of
theta gives an invariant state (all the vectors of an orbit have the same shift).
Run (10 s): PYTHONPATH=src:agents/opus-5.5-high/scripts python \
agents/opus-5.5-high/scripts/e6_no_susy_moduli_edge.py
"""

import json

import e6_no_susy_orbits as no
import e6_no_susy_yukawa_states as st
import numpy as np

from strings4d import front_a3 as fa


def num(m):
    return np.array(m.tolist(), float)


def block(gram, proj):
    """Map from lattice coordinates to orthonormal coordinates of the projection."""
    w, u = np.linalg.eigh(proj @ gram @ proj.T)
    return u[:, w > 1e-9] * np.sqrt(w[w > 1e-9])


def edge(ref, d):
    left, right, act = num(ref.gram_l), num(ref.gram_r), num(ref.A)
    lat, form = ref.lats[6], left - right
    proj = sum((-1) ** k * np.linalg.matrix_power(act, k) for k in range(6)) / 6
    basis = num(lat.basis)
    c = np.array(d) / 2 @ num(ref.I.basis) @ form @ basis.T @ lat.dual_u_inv
    c = c - np.round(c)
    v = np.array(fa._short_shifted(lat.dual_maj, c, 3 + 1e-6))
    p = (v + c) @ lat.dual_u @ np.linalg.inv(form @ basis.T)
    pl, pr = (np.einsum("ni,ij,nj->n", p, g, p) for g in (left, right))
    ok = abs(pl - pr - 1) < 1e-6
    p = p[ok & (abs(pr - 1) < 1e-6)]
    a, b = p @ block(left, proj), p @ block(right, proj)
    t = np.einsum("ni,nj->nij", a, b).reshape(len(p), -1)
    moving = int((abs(t).max(1) > 1e-6).sum())
    # finite check: boost along the first moving vector
    k = int(np.argmax(abs(t).max(1)))
    x, y = np.linalg.norm(a[k]), np.linalg.norm(b[k])
    low = (y * np.cosh(.05) - x * np.sinh(.05)) ** 2 - y**2
    return {"below p_R^2 = 1": int((ok & (pr < 1 - 1e-6)).sum()), "at p_R^2 = 1": len(p),
            "moving": moving, "block": (a.shape[1], b.shape[1]),
            "largest entry of the sum": float(abs(t.sum(0)).max()),
            "span": int(np.linalg.matrix_rank(t, 1e-6)), "p_R^2 - 1 after a boost 0.05": low}


if __name__ == "__main__":
    ref = st.frame()[1]
    for model in json.loads(no.DATA.read_text())["models"]:
        print(model["index"], edge(ref, model["d"]))
