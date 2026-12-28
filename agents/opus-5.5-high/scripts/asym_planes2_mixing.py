# ruff: noqa: E501, E741
r"""One operator per quark type: Q_i u_a H_b phi_c with the exact tensor C.  How large can V_cb be?  (task asym-planes-2, part 2)

M_ia = h_(a+i) phi_(a+2i): the nine numbers h_b phi_c in another order.  det M = h0 h1 h2 (phi0^3 + phi1^3 + phi2^3) - phi0 phi1 phi2 (h0^3 + h1^3 + h2^3): it vanishes when h and phi lie on one cubic of the Hesse pencil.
Rank one: h and phi are corners of the same triangle of the pencil (4 triangles, 3 x 3 pairs each); the left direction of the heavy quark is then a corner too.
Near a corner h = e0 + x, phi = e0 + y:  m_c^2 + m_u^2 = |x|^2 + |y|^2 + ... and the heavy direction moves only by x1 y2, x2 y1.  So with the same corner up and down
  |V_cb|^2 + |V_ub|^2 <= ((r_c^2 + r_u^2 + r_s^2 + r_d^2) / 2)^2  up to higher order,   r = mass / heaviest.
The numerical part maximises (|V_cb|^2 + |V_ub|^2)^(1/2) with the measured ratios and |V_tb| > 0.9.  The rank-one points are finite in number (taking logarithms, h(a+i) phi(a-i) = u(i) v(a) leaves only cube roots of unity; with a zero in h or phi only the coordinate corners).  Fixed starts (seed 0): it is a search for a counterexample, not a draw of coefficients.
Run: python FILE OUT.json
"""
import json
import sys

import numpy as np
import sympy as sp
from asym_planes2_tensors import W3, yukawa
from scipy.optimize import minimize

MEASURED = {"u/t": 7e-6, "c/t": .0033, "d/b": .001, "s/b": .019, "V_cb": .041, "V_ub": .0038, "V_us": .225}


def symbolic():
    h, f = sp.symbols("h0:3"), sp.symbols("f0:3")
    M = sp.Matrix(3, 3, lambda i, a: h[(a + i) % 3] * f[(a + 2 * i) % 3])
    d = sp.expand(M.det() - (h[0] * h[1] * h[2] * sum(x**3 for x in f) - f[0] * f[1] * f[2] * sum(x**3 for x in h)))
    return bool(d == 0)


def corners():
    """The four triangles: the coordinate corners and (1, w^a, w^b)."""
    t = [[np.eye(3)[i] for i in range(3)]]
    return t + [[np.array([1, W3**a, W3**((k - a) % 3)]) for a in range(3)] for k in range(3)]


def rank_one():
    """Singular values and left direction for all pairs of corners: rank one exactly inside one triangle?"""
    T = corners()
    good = [(i, a, j, b) for i in range(4) for a in range(3) for j in range(4) for b in range(3) if np.linalg.matrix_rank(yukawa(T[i][a], T[j][b]), tol=1e-9) == 1]
    left = [np.linalg.svd(yukawa(T[i][a], T[j][b]))[0][:, 0] for i, a, j, b in good]
    pts = [x / np.linalg.norm(x) for t in T for x in t]
    return len(good), all(i == j for i, _, j, _ in good), max(1 - max(abs(np.vdot(p, v)) for p in pts) for v in left)


def pair(x):
    z = (x[:12] + 1j * x[12:]).reshape(4, 3)
    U, s, _ = np.linalg.svd(yukawa(z[0], z[1]))
    D, t, _ = np.linalg.svd(yukawa(z[2], z[3]))
    return np.abs(U.conj().T @ D)[::-1, ::-1], s / s[0], t / t[0]     # rows u, c, t; columns d, s, b


def biggest(scale=1., starts=16, light=False):
    """Largest (|V_cb|^2 + |V_ub|^2)^(1/2) with c/t and s/b at scale times the measured ones (u and d free unless `light`)."""
    rc, rs = scale * MEASURED["c/t"], scale * MEASURED["s/b"]
    rng, best = np.random.default_rng(0), (0, None)

    def f(x, p):
        V, s, t = pair(x)
        o = np.log(s[1] / rc)**2 + np.log(t[1] / rs)**2
        if light:
            o += np.log(s[2] / (scale * MEASURED["u/t"]))**2 / 9 + np.log(t[2] / (scale * MEASURED["d/b"]))**2
        return p * o + 100 * p * max(.9 - V[2, 2], 0)**2 - np.log(np.hypot(V[0, 2], V[1, 2]) + 1e-12)
    for _ in range(starts):
        T, i = corners(), rng.integers(4, size=1)[0]
        c = np.array([T[i][k] for k in rng.integers(3, size=4)]) + .03 * (rng.normal(size=(4, 3)) + 1j * rng.normal(size=(4, 3)))
        x = np.r_[c.real.ravel(), c.imag.ravel()]
        for p in (1., 30., 1000.):
            x = minimize(f, x, args=(p,), method="BFGS", options={"maxiter": 150}).x
        V, s, t = pair(x)
        if V[2, 2] > .89 and abs(np.log(s[1] / rc)) < .1 and abs(np.log(t[1] / rs)) < .1:
            v = float(np.hypot(V[0, 2], V[1, 2]))
            if v > best[0]:
                best = (v, [float(z) for z in (*s, *t, V[1, 2], V[0, 2], V[0, 1], V[2, 2])])
    bound = (rc**2 + rs**2) / 2
    return {"ratios": [rc, rs], "largest": best[0], "bound at leading order, u and d at zero": bound, "bound with u and d at their largest": rc**2 + rs**2, "point": best[1]}


if __name__ == "__main__":
    out = {"determinant identity": symbolic(), "rank one pairs of corners": rank_one()}
    print(out, flush=True)
    for k in (1., 3., 10.):
        out[f"V at ratios x {k:g}"] = biggest(k)
        print(k, out[f"V at ratios x {k:g}"], flush=True)
    out["with u and d measured"] = biggest(1., light=True)
    print(out["with u and d measured"])
    out["measured"] = MEASURED
    with open(sys.argv[1], "w") as fh:
        json.dump(out, fh, indent=1, default=str)
