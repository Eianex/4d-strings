# ruff: noqa: E501
r"""D = 4, N = 1: three 16s of SO(10), one per plane and none at the fixed points, with a symmetry that turns the three planes by a half turn (W -> -W) and treats the three alike (task origin-14).

Symmetric Z3 on E8 x E8, right turn (1/3, 1/3, -2/3), shift V, one Wilson line a in the third plane.  SO(10) = first five coordinates; x -> x SPIN places the SU(4) part in coordinates 6-8.
Symmetry: X -> -X (with a translation: theta V goes to V + a, a to -a) times w on the charges, w V = V + a, w a = -a modulo Lambda, w = 1 on SO(10).
Checks: level matching, spectrum, anomalies, w is an isometry of Lambda, maps the charges of fixed points n to 1 - n, and fixes the charges of the three 16s.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""
import numpy as np
import origin2_weights as ow
from origin3_families import SPIN, e8_roots, in3

V3 = np.r_[np.zeros(5), np.array([0, 0, 1, -1]) @ SPIN, [-1, 0, 1, 1, 1, 0, 0, 0]]        # 3 V
A3 = np.r_[np.zeros(5), np.array([0, 1, -1, 0]) @ SPIN, [2, 0, 0, 0, 0, 0, 0, 0]]         # 3 a = root + (alpha + beta)


def key(x):
    return tuple(np.round(x, 4) + 0.0)


def refl(r):
    return np.eye(16) - np.outer(r, r)          # root r, norm 2


def symmetry():
    al, be = np.zeros(16), np.zeros(16)
    al[8:10], be[8:10] = (1, 1), (1, -1)
    return refl(np.r_[A3[:8], np.zeros(8)]) @ refl(al) @ refl(be)


def twisted(s3, n2):
    """Charges P + s3/3 of norm n2, P in E8 + E8."""
    e = ow.e8_vectors(8) / 2
    a, b = e + s3[:8] / 3, e + s3[8:] / 3
    na, nb = (a**2).sum(1), (b**2).sum(1)
    a, na, b, nb = a[na < n2 + 1e-6], na[na < n2 + 1e-6], b[nb < n2 + 1e-6], nb[nb < n2 + 1e-6]
    i, j = np.nonzero(np.abs(na[:, None] + nb[None] - n2) < 1e-6)
    return np.hstack([a[i], b[j]])


def model():
    r = e8_roots()
    pv, pa = np.rint(r @ V3).astype(int) % 3, np.rint(r @ A3).astype(int) % 3
    return {"roots": r[(pv == 0) & (pa == 0)], "U": r[(pv == 1) & (pa == 0)], "T": [twisted(V3 + n * A3, 4 / 3) for n in range(3)], "Tosc": [twisted(V3 + n * A3, 2 / 3) for n in range(3)]}


def left_handed(m, s=1):
    """(charges, multiplicity): U once per plane; 9 equal fixed points per n; oscillators three times.  s: sign of the twisted hand, fixed by the anomaly."""
    return [(m["U"], 3), *[(x, 9 * s) for x in m["T"]], *[(x, 27 * s) for x in m["Tosc"]]]


def spinors(p):
    """Net number of 16 in a list of charges: SO(10) part (+-1/2)^5, by parity of the minus signs."""
    q = p[(np.abs(np.abs(p[:, :5]) - 0.5) < 1e-6).all(1)]
    s = np.prod(np.sign(q[:, :5]), axis=1)
    return int((s > 0).sum()) // 16, int((s < 0).sum()) // 16


def report():
    m = model()
    w = symmetry()
    g = np.array([V3, A3]) @ np.array([V3, A3]).T
    z = np.random.default_rng(0).normal(size=(5, 16))
    an = {}
    for s in (1, -1):
        ms = left_handed(m, s)
        an[s] = max(abs(sum(k * ((p @ x) ** 3).sum() for p, k in ms) - (x @ x) / 4 * sum(k * (p @ x).sum() for p, k in ms)) for x in z)
    s = min(an, key=an.get)
    fam = m["U"][(np.abs(np.abs(m["U"][:, :5]) - 0.5) < 1e-6).all(1)]
    images = all({key(x) for x in m[t][n] @ w.T} == {key(x) for x in m[t][(1 - n) % 3]} for t in ("T", "Tosc") for n in range(3))
    # cubic couplings of two family states with an untwisted boson: p1.p2 = -1
    return {"level (3V)^2, (3V)(3a), (3a)^2": np.rint([g[0, 0], g[0, 1], g[1, 1]]).astype(int).tolist(), "roots": len(m["roots"]), "U charges": len(m["U"]), "T charges by n": [len(x) for x in m["T"]], "T osc": [len(x) for x in m["Tosc"]],
            "16, 16bar per plane": spinors(m["U"]), "16, 16bar at fixed points": [spinors(np.vstack([a, b])) for a, b in zip(m["T"], m["Tosc"], strict=True)], "anomaly residual by twisted sign": {k: float(f"{v:.1e}") for k, v in an.items()},
            "w V = V + a, w a = -a": (in3((w @ V3 - V3 - A3)[:8]) and in3((w @ V3 - V3 - A3)[8:]), in3((w @ A3 + A3)[:8]) and in3((w @ A3 + A3)[8:])), "w maps fixed points n to 1 - n": images,
            "w keeps U": {key(x) for x in m["U"] @ w.T} == {key(x) for x in m["U"]}, "w fixes the 16s": bool(np.allclose(fam @ w.T, fam)), "pairs of family charges with p.p' = -1": int((np.abs(fam @ fam.T + 1) < 1e-6).sum()), "sign": s}


if __name__ == "__main__":
    for k, v in report().items():
        print(k, ":", v)
