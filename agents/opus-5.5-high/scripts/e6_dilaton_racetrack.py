"""Two or more hidden condensates against each other (racetrack), dilaton alone.

W = sum_j P_j N_j 2.5 (.216^3) (prod m)^(1/N_j) exp(-(2 pi k_j/N_j)(4 pi S + t_j)),
all charged fields held by hand (best case: a field-dependent mass can only add conditions). One
mass per flavour (sum T of them). Ranges fixed in reports/local-dilaton.md before the run: P 1/3-3
and masses 1e-6-1 log-uniform, t = 0 +- 3 uniform, phases of P uniform.
Potential: V = e^K (|2 ReS W' - W|^2 - 3 |W|^2), K = -ln(2 ReS). Method 1: roots of 2 ReS W' = W by
Newton from a grid. Method 2: local minima of V itself on a grid of (Re S, Im S), refined.
Also the largest Re S that the ranges allow at all (best corner: fast factor with every mass 1, slow
factor with every mass 1e-6, prefactors 3 and 1/3), without and with the +-3 of the thresholds.
`balance`: in 10^6 draws, how often some pair of terms a_i A_i exp(-a_i S) is equal within a factor
3 anywhere in the window of Re S, both of them being the largest there (needed for a minimum).
Run: python FILE [--save]
"""

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

OUT = Path(__file__).resolve().parents[1] / "data" / "e6_dilaton_racetrack.json"
PI, MP = math.pi, 2.435e18
# (N, level, sum of T(R)); all the matter massive, although for the dot models it is chiral
MODELS = {
    "S5c rational point": [(3, 1, 1), (3, 2, 22), (2, 2, 31)],
    "S5 rational point": [(2, 1, 2), (3, 2, 22), (2, 2, 25)],
    "S5b rational point": [(2, 1, 3), (3, 2, 20), (2, 2, 23)],
    "golay (2,1,13/3)": [(2, 1, 9)] * 3 + [(3, 2, 24), (2, 4, 69)],
    "1010 (1,2,14/3)": [(2, 1, 11), (4, 2, 18), (2, 2, 35), (2, 4, 54)],
    "0110 (1,1,17/3)": [(2, 1, 10), (2, 1, 13), (2, 2, 20), (2, 4, 38)],
}
LOW, HIGH = 14 / 8 / PI, 25 / 4 / PI            # 1/alpha 14-25 for a visible level 2 or 1


def potential(a, c, s):
    e = c * np.exp(-a * s[..., None])
    w, d = e.sum(-1), (-a * e).sum(-1)
    x = s.real
    return (abs(2 * x * d - w)**2 - 3 * abs(w)**2) / 2 / x


def study(a, c, period):
    x, y = np.linspace(.05, 4, 159), np.linspace(0, period, 97)[:-1]
    s = x[:, None] + 1j * y[None]
    # method 1
    z = s[::4, ::4].ravel()
    for _ in range(60):
        e = c * np.exp(-a * z[:, None])
        f, d, dd = e.sum(1), (-a * e).sum(1), (a * a * e).sum(1)
        g = 2 * z.real * d - f                     # g(z, z*): dg/dz = 2 x w'', dg/dz* = w'
        p, q = 2 * z.real * dd, d
        with np.errstate(all="ignore"):
            h = -(np.conj(p) * g - q * np.conj(g)) / (abs(p)**2 - abs(q)**2)
        h = np.where(np.isfinite(h), h, 0)
        z = z + h * np.minimum(1, .05 / np.maximum(abs(h), 1e-30))
        z = np.where((z.real > .02) & (z.real < 8), z, .05 + 1j * z.imag)
    e = c * np.exp(-a * z[:, None])
    r = abs(2 * z.real * (-a * e).sum(1) - e.sum(1)) / abs(e).sum(1)
    roots = sorted({round(float(t.real), 3) for t in z[(r < 1e-8) & (z.real > .06)]})
    # method 2; scaled by the steepest exponential so that the grid search is not flat
    v = potential(a, c, s)
    pad = np.pad(v, ((0, 0), (1, 1)), mode="wrap")
    near = np.array([pad[1 + i:pad.shape[0] - 1 + i, 1 + j:pad.shape[1] - 1 + j] for i in (-1, 0, 1)
                     for j in (-1, 0, 1) if i or j])
    out = []
    for i, j in np.argwhere((v[1:-1] < near).all(0)):
        t = s[i + 1, j]
        n = abs(v[i + 1, j])
        r = minimize(lambda u, n=n: potential(a, c, np.array(complex(*u))) / n, [t.real, t.imag],
                     method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-13, "maxiter": 2000})
        m = complex(*r.x)
        if m.real > .06:
            e = c * np.exp(-a * m)
            out.append((m.real, float(potential(a, c, np.array(m))),
                        abs(e.sum()) / math.sqrt(2 * m.real) * MP))
    return roots, out


def corner(groups, t):
    """max over pairs of ln(a_f A_f / a_s A_s) / (a_f - a_s), a = 8 pi^2 k / N, a_f > a_s."""
    best = 0.
    for ns, ks, fs in groups:
        for nf, kf, _ in groups:
            d = kf / nf - ks / ns
            if d > 1e-9:
                x = math.log(9 * kf / ks) + fs / ns * math.log(1e6)
                x += 2 * PI * t * (kf / nf + ks / ns)
                best = max(best, x / 8 / PI**2 / d)
    return round(best, 3)


def balance(groups, rng, draws=10**6):
    n, k, t = np.array(groups, float).T
    a, hit = 8 * PI**2 * k / n, 0
    for _ in range(10):
        m = draws // 10
        lm = np.stack([math.log(1e-6) * rng.random(
            (m, int(i)), dtype=np.float32).sum(1) for i in t], 1)
        lc = math.log(3) * rng.uniform(-1, 1, (m, len(n))) + np.log(n * a) + lm / n
        lc -= 2 * PI * k / n * rng.uniform(-3, 3, (m, len(n)))
        ok = np.zeros(m, bool)
        for s in np.linspace(LOW, HIGH, 60):
            e = lc - a * s
            e = np.sort(np.stack([e[:, a == b].max(1) for b in np.unique(a)], 1), axis=1)
            ok |= e[:, -1] - e[:, -2] < math.log(3)
        hit += int(ok.sum())
    return hit / draws


def main(save, draws=300):
    rng, res = np.random.default_rng(6391), {}
    for name, groups in MODELS.items():
        n, k, t = np.array(groups, float).T
        a = 8 * PI**2 * k / n
        found, wide, best, both, any_min, gravitino, positive = 0, 0, 0., 0, 0, [], 0
        for _ in range(draws):
            lm = np.array([rng.uniform(math.log(1e-6), 0, int(i)).sum() for i in t])
            c = 3**rng.uniform(-1, 1, len(n)) * n * 2.5 * .216**3 * np.exp(
                lm / n - 2 * PI * k / n * rng.uniform(-3, 3, len(n)) + 2j * PI * rng.random(len(n)))
            c *= 2**1.5                                       # as in e6_dilaton_hidden.scale
            roots, mins = study(a, c, 2 * PI / (8 * PI**2 / 6))
            any_min += bool(mins)
            hit = [m for m in mins if LOW <= m[0] <= HIGH]
            found += bool(hit)
            wide += any(10 / 8 / PI <= m[0] <= 30 / 4 / PI for m in mins)
            low = [m[0] for m in mins if m[1] < 0]
            both += len(low) == len(roots) and all(
                min(abs(m - r) for r in roots) < 3e-3 for m in low)
            positive += sum(m[1] > 0 for m in hit)
            gravitino += [m[2] for m in hit]
            best = max([best] + [m[0] for m in mins])
        res[name] = {"factors (N, k, sum T)": groups,
                     "k/N": [round(x, 3) for x in (k / n).tolist()],
                     "draws": draws, "with a local minimum of V at Re S > .06": any_min,
                     "in the window": found, "in the wide window": wide,
                     "largest Re S of a minimum": round(best, 3),
                     "window minima with V > 0": positive,
                     "balance of two different terms in the window (10^6 draws)": balance(
                         groups, rng),
                     "draws where the two methods give the same list": both,
                     "largest Re S of the ranges, thresholds 0 and +-3": [corner(groups, 0), corner(
                         groups, 3)],
                     "m_3/2 (GeV) of the window minima: smallest, median, largest": [
                         float(f"{x:.2g}") for x in np.quantile(gravitino, [0, .5, 1])]
                     if gravitino else None}
        print(name, res[name], flush=True)
    # control: textbook racetrack that must give a minimum
    a = 8 * PI**2 * np.array([1 / 6, 1 / 7])
    c = np.array([1., -.3])
    res["control SU(6) x SU(7), level 1"] = {"roots": (r := study(a, c, 42 / 4 / PI))[0],
        "minima": r[1], "formula for a flat Kahler potential": float(
            math.log(1 / .3 * a[0] / a[1]) / (a[0] - a[1]))}
    print(res["control SU(6) x SU(7), level 1"])
    if save:
        OUT.write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main("--save" in sys.argv)
