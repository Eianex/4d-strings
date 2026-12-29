"""String 219: the vacuum with a cubic top (two numbers tuned) and the reserved observables.

The light Higgs is asked in the class {P7+, D1d, D3-d}, the one with couplings to two light 10 of
the same class (su5su2_index.py).  That class has one family 5b more than 5, so its doublet needs
two numbers: the 24 (or N8 with it) and E1d.  The down type then follows from 10 5b 5b, where the
Higgs and one lepton doublet share a class and are not told apart by any charge.
Run: python su5su2_reserved.py FIRST LAST [OUT.json]
"""

import json
import sys

import mpmath as mp
import numpy as np
import su5su2_point as sp
import su5su2_vacuum as sv
from scipy.optimize import brentq

ROWS, COLS = ["P7+", "D1d", "D3-d"], ["d1-u", "d3-u", "d4u", "d5-u"]
GRID = np.linspace(-0.9, 0.9, 13)


def block(p, a, e1):
    p.a = a
    y, bad = p.solve(a, {"E1d": e1, "E8d": 0.2, "N6": 0.2})
    return y, bad, p.matrix(ROWS, COLS, y, sv.Y5["weak"])


def points(p):
    """[(value of the 24, E1d)] with a massless doublet in the class: the entry D3-d d4u vanishes,
    and the determinant of the other three columns too."""

    def first(a, e1):
        return block(p, a, e1)[2][2, 2]

    v = [first(a, 0.2) for a in GRID]
    out = []
    for lo, hi, f, g in zip(GRID, GRID[1:], v, v[1:], strict=False):
        if f * g >= 0:
            continue

        def rest(e1, lo=lo - 0.1, hi=hi + 0.1):
            a = brentq(first, lo, hi, args=(e1,), xtol=1e-15)
            return np.linalg.det(block(p, a, e1)[2][:, [0, 1, 3]]), a

        prev = None
        for e1 in np.geomspace(0.03, 0.6, 12):
            try:
                d = rest(e1)[0]
                if prev and prev[1] * d < 0:
                    root = brentq(lambda t: rest(t)[0], prev[0], e1, xtol=1e-14)
                    out.append((rest(root)[1], root))
                prev = e1, d
            except ValueError:
                prev = None
    return out


def couplings(p, x, left, mid, right, names):
    """Tensor of light 10, 5b, 5b couplings with up to five vevs: Q d^c L, u^c d^c d^c, e^c L L.
    SU(5) makes it odd under the exchange of the two 5b."""
    full = np.append(x, p.a)
    a, b, c = names
    t = np.zeros((len(a), len(b), len(c)))
    for i, r in enumerate(a):
        for j, s in enumerate(b):
            for k, u in enumerate(c):
                key = "t", r, s, u
                if key not in p.cache:
                    z = [p.w.split(q) for q in (r, s, u)]
                    p.w.odd = True
                    p.cache[key] = p.c.polynomial([q[0] for q in z], [q[1] for q in z], 0.2)
                    p.w.odd = False
                sign = -1 if p.w.split(s)[0] > p.w.split(u)[0] else 1
                t[i, j, k] = sign * sv.evaluate(p.cache[key], full)
    assert abs(t + t.transpose(0, 2, 1)).max() < 1e-12
    return np.einsum("ijk,ai,bj,ck->abc", t, left, mid, right)


def refine(p, y, a):
    """V = F^2 + D^2 after Newton steps with 60 digits (the coefficients are taken as exact)."""
    mp.mp.dps = 60
    kappa, a = 1 / (2 * mp.pi**2), mp.mpf(a)
    x = [mp.mpf(float(v)) for v in y]
    free = [p.names.index(n) for n in ("E4+u", "E5+u", "E6-d", "N8", "W1")]
    polys = [
        [(mp.mpf(float(c)), [int(k) for k in e]) for c, e in zip(*q, strict=True)]
        for q in p.slope.values()
    ]
    fi = [10, 1, 0]

    def conditions(x):
        full = [*x, a]
        d = [
            mp.fsum(int(q[k]) * v * v for q, v in zip(p.q, x, strict=True)) - kappa * fi[k]
            for k in range(3)
        ]
        d.append(mp.fsum(int(t) * v * v for t, v in zip(p.t3, x, strict=True)))
        f = [
            mp.fsum(c * mp.fprod(v**k for v, k in zip(full, e, strict=True)) for c, e in q)
            for q in polys
        ]
        return d + f

    for _ in range(12):
        r = conditions(x)
        if mp.fsum(z * z for z in r) < mp.mpf(10) ** -80:
            break
        jac = np.zeros((len(r), len(free)))
        for j, i in enumerate(free):
            z = list(x)
            z[i] += mp.mpf(10) ** -25
            jac[:, j] = [
                float((u - v) * mp.mpf(10) ** 25) for u, v in zip(conditions(z), r, strict=True)
            ]
        scale = max(abs(z) for z in r)
        step = np.linalg.lstsq(jac, np.array([float(z / scale) for z in r]), rcond=1e-10)[0]
        for j, i in enumerate(free):
            x[i] -= mp.mpf(float(step[j])) * scale
    move = max(abs(u - float(v)) for u, v in zip(x, y, strict=True))
    return float(mp.log10(mp.fsum(z * z for z in conditions(x)) + mp.mpf(10) ** -110)), float(move)


def thresholds(p, y, weak, colour):
    """Shift of (1/alpha_1, 1/alpha_2, 1/alpha_3) at the string scale from the heavy pairs, whose
    masses are taken as the entries times the string scale, order-one factors not included."""
    logs = {"L": weak, "d": colour, "Q": p.tens(y, "Q"), "u": p.tens(y, "u"), "e": p.tens(y, "e")}
    logs = {k: -np.log([m for m in np.linalg.svd(v)[1] if m > 1e-9]).sum() for k, v in logs.items()}
    b = {"L": (0.6, 1, 0), "d": (0.4, 0, 1), "Q": (0.2, 3, 2), "u": (1.6, 0, 1), "e": (1.2, 0, 0)}
    return -sum(np.array(b[k]) * logs[k] for k in b) / (2 * np.pi)


def study(seed):
    p = sp.Point(seed)
    big, small, tens = (p.w.components(k) for k in ("PD", "pd", "TQ"))
    found = []
    for a, e1 in points(p):
        y, bad, _ = block(p, a, e1)
        weak, colour = p.fives(y, "weak"), p.fives(y, "colour")
        u, sw, vw = np.linalg.svd(weak)
        st = np.linalg.svd(colour)[1]
        if sw[-1] > 1e-9 or sw[-2] < 1e-7:
            continue
        doublets = vw[len(sw) - 1 :]
        dc = np.linalg.svd(colour)[2][len(st) :]
        lq, lu, le = (sp.light(p.tens(y, z))[0] for z in "Que")
        up = lq @ sp.yukawa(p, y, dict(zip(big, u[:, -1], strict=True)), tens, tens, 5) @ lu.T
        # the class of the Higgs holds two light doublets; the down Higgs is the one that couples
        # most to the light 10 and d^c, the other is a lepton (the most favourable choice)
        inside = np.array([n in COLS for n in small])
        w, sv2, _ = np.linalg.svd(doublets[:, inside])
        two = w[:, :2].T @ doublets
        others = w[:, 2:].T @ doublets
        qdl = couplings(p, y, lq, dc, two, (tens, small, small))
        _, _, turn = np.linalg.svd(qdl.reshape(-1, 2), full_matrices=True)
        hd, l3 = turn @ two
        leptons = np.vstack([l3, others])
        down = couplings(p, y, lq, dc, hd[None], (tens, small, small))[..., 0]
        elec = couplings(p, y, le, leptons, hd[None], (tens, small, small))[..., 0]
        lv = couplings(p, y, lq, dc, leptons, (tens, small, small))
        bv = couplings(p, y, lu, dc, dc, (tens, small, small))
        # up quark basis: proton needs u^c of the first family and one common d^c
        uu, su, vu = np.linalg.svd(up)
        lv1, bv1 = np.einsum("i,ijk->jk", uu[:, 2], lv), np.einsum("i,ijk->jk", vu[2], bv)
        ud, sd, vd = np.linalg.svd(down)
        se = np.linalg.svd(elec)[1]
        lv1, bv1 = vd @ lv1, vd @ bv1 @ vd.T
        ex = max(
            abs(lv1[k, m] * bv1[k, j])
            for k in range(3)
            for m in range(3)
            for j in range(3)
            if j != k
        )
        found.append(
            {
                "seed": seed,
                "vevs": dict(
                    zip([*p.names, "A1"], [*np.round(y, 5).tolist(), round(a, 5)], strict=True)
                ),
                "F and D": bad,
                "log10 V with 60 digits, largest move of a vev": refine(p, y, a),
                "shift of 1/alpha at the string scale by heavy pairs": thresholds(
                    p, y, weak, colour
                )
                .round(2)
                .tolist(),
                "light doublet pairs": int((sw < 1e-9).sum()),
                "lightest heavy doublet": sw[-2],
                "lightest triplet": st[-1],
                "families": [len(lq), len(lu), len(le), len(dc), len(leptons)],
                "H_u": sp.show(u[:, -1], big),
                "H_d": sp.show(hd, small),
                "up": su.tolist(),
                "down": sd.tolist(),
                "leptons": se.tolist(),
                "mixing": abs(uu.T @ ud).round(3).tolist(),
                "largest Q dc L": abs(lv).max(),
                "largest uc dc dc": abs(bv).max(),
                "largest product with the first up quark and one common dc": ex,
            }
        )
    return found


def main(first, last, path=None):
    out = []
    for seed in range(first, last):
        for f in study(seed):
            out.append(f)
            print(json.dumps(f, default=float), flush=True)
    print(last - first, "seeds,", len({f["seed"] for f in out}), "with a point")
    if path:
        with open(path, "w") as f:
            json.dump(out, f, indent=1, default=float)


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]), *sys.argv[3:4])
