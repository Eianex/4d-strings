"""S5c, point 3, part 2: masses of the leftovers when m_3/2 comes from the hidden condensate.

W = (Lambda^8 m_h)^(1/3), m_h = 4 138 (8 21 26 + 8 22 25) in e6_v21_fields.json. A factor
1 + c X Xbar in m_h gives the pair X Xbar a fermion mass c m_3/2 / 3 without powers of the vevs.

`zero_modes`  second derivation: number of zero modes of dX and dXbar with twist fields of
              fractions k_i on the sphere, sum k_i - 1 and sum (1 - k_i) - 1 (0 if there is none).
`masses`      fermion mass from the covariant second derivative of W, all derivatives numerical.
`allowed`     order of the hidden mass with and without each pair (charges, H-momenta, labels).
`off_fields`  shift of the switched-off fields 3, 5, 6, 28 at point 3, linear order.
`main`        tests A and B with lambda = c / 3 drawn in the three ranges of the rule.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;agents/opus-5.5-high/exotics python FILE JOINT.json
"""

import json
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "data" / "e6_s5c_hidden_mass.json"
PAIRS = {"octet 1": (1, 9), "octet 2": (183, 185), "triplet 1": (0, 7), "triplet 2": (186, 182),
         "(3,2) pair": (163, 112)}
HIDDEN = (4, 138)
LAMBDA = {"0.3 to 3": (.3, 3.), "0.1 to 3": (.1, 3.), "0.3 to 10": (.3, 10.)}
OFF = (3, 5, 6, 28)
G_ST = .7 / 1.41 / .34961542303466187                 # as in s5c-joint; order-5 couplings carry it


def zero_modes(fractions):
    k = [x for x in fractions if x % 1]
    if not k:
        return 0, 0
    return max(sum(k) - 1, 0), max(sum(1 - x for x in k) - 1, 0)


def plane1(sectors):
    return [str(x) for x in zero_modes([Fr(int(a), 6) for a in sectors])]


# ------------------------------------------------------------------ supergravity with numbers
def fermion(h, c, k, power, big, s0=.25, w0=1.):
    """Mass of X Y in units of m_3/2; fields s, X, Y, phi.
    K = |s|^2 + |X|^2 + |Y|^2 + |phi|^2 + (h X Y |s|^2 + c.c.)
    W = w0 [s (1 + c X Y) / s0]^power + big phi [s (1 + k X Y) - s0], phi such that D_s W = 0."""
    phi = -w0 * (power / s0 + s0) / big if big else 0.
    x0 = np.array([s0, 0, 0, phi], complex)
    e, d = np.eye(4), 1e-3

    def kahler(z, y):
        return z @ y + h * z[1] * z[2] * z[0] * y[0] + np.conj(h) * y[1] * y[2] * y[0] * z[0]

    def w(z):
        xy = z[1] * z[2]
        return w0 * (z[0] * (1 + c * xy) / s0)**power + big * z[3] * (z[0] * (1 + k * xy) - s0)

    def diff(f, i):
        return lambda z: (f(z + d * e[i]) - f(z - d * e[i])) / 2 / d

    y0, r = x0.conj(), range(4)
    kz = [diff(lambda z: kahler(z, y0), i) for i in r]
    dw = [diff(w, i) for i in r]
    cov = np.array([dw[i](x0) + kz[i](x0) * w(x0) for i in r])
    metric = np.array([[diff(lambda y, i=i: diff(lambda z: kahler(z, y), i)(x0), j)(y0)
                        for j in r] for i in r])
    third = np.array([diff(lambda y: diff(diff(lambda z: kahler(z, y), 1), 2)(x0), j)(y0)
                      for j in r])
    gamma = np.linalg.solve(metric.T, third)
    kk = [f(x0) for f in kz]
    m = (diff(dw[1], 2)(x0) + diff(kz[1], 2)(x0) * w(x0) + kk[1] * cov[2] + kk[2] * cov[1]
         - kk[1] * kk[2] * w(x0) - gamma @ cov)
    return complex(m / w(x0)), complex(cov[0] / w(x0))


def masses():
    h, c, k, s = .7 - .4j, 1.1 + .3j, -.6 + .9j, .25
    rows = {"h alone, W constant": (fermion(h, 0, 0, 0, 0), 0),
            "hidden mass, c alone": (fermion(0, c, 0, 1 / 3, 0), c / 3),
            "hidden mass, c and h": (fermion(h, c, 0, 1 / 3, 0), (c - h) / 3),
            "h, s fixed by phi": (fermion(h, 0, 0, 0, 5.), h * s**2),
            "c, h, k, s fixed by phi": (fermion(h, c, k, 1 / 3, 5.),
                                        c / 3 + h * s**2 - k * (1 / 3 + s**2))}
    return {n: {"numerical": g[0], "formula": f, "D_s W / W": g[1]} for n, (g, f) in rows.items()}


# ------------------------------------------------------------------ selection rules
def allowed(on):
    from e6_v18_family import S, T, low
    from e6_v21 import Vevs
    inv, v = {x: i for i, x in enumerate(S)}, Vevs(T, [S[i] for i in on], 2)
    out = {}
    for n, p in {"hidden mass": (), **PAIRS}.items():
        t = v.terms((*HIDDEN, *p), 3)
        mon = {tuple(sorted(inv[i] for i in m)): x for m, x in t.items()}
        out[n] = {"order": low((*HIDDEN, *p), on), "terms": [[*m, x] for m, x in mon.items()],
                  "zero modes of plane 1": [plane1([T.a[i] for i in (*HIDDEN, *p)] + [
                      T.a[S[i]] for i in m]) for m in mon]}
    pair = [T.a[i] for i in PAIRS["(3,2) pair"]]
    return out, {"pair alone": plane1(pair), "pair and theta, thetabar": plane1([*pair, 1, 5]),
                 "pair and theta^2, thetabar^2": plane1([*pair, 2, 4]),
                 "pair and theta^3, theta^3": plane1([*pair, 3, 3])}


# ------------------------------------------------------------------ switched-off fields
def off_fields(c3):
    """V = sum_i |phi_a d_i P_a + F_i|^2 + soft: phi_a at the minimum, in units of m_3/2 / g."""
    v3 = c3["verdict"]
    on = v3["supports"]
    z = dict(zip(on, np.array(v3["vevs"]) * np.exp(1j * np.array(v3["phases"])), strict=True))
    out, jac = {}, np.zeros((4, len(on)), complex)
    pieces = {a: [] for a in OFF}
    for f, (re, im) in c3["W"]:
        a = [i for i in f if i in OFF]
        rest = [i for i in f if i not in OFF]
        if len(a) == 1 and all(i in z for i in rest):
            val = (re + 1j * im) * np.prod([z[i] for i in rest]) * (G_ST if len(f) == 5 else 1)
            pieces[a[0]].append((len(f), val))
            for i in rest:
                jac[OFF.index(a[0]), on.index(i)] += val / z[i]
    for a, p in pieces.items():
        out[f"field {a}"] = {"terms (order, |value|)": [[n, abs(x)] for n, x in p],
                             "sum": abs(sum(x for _, x in p))}
    m = jac.conj() @ jac.T                                         # mass^2 of the four fields
    out["masses of the off fields, units of 1 / sqrt(alpha')"] = np.sqrt(np.linalg.eigvalsh(m))
    # the constant drops out where sum P_a = 0; the stored point has a residue: vary it
    src = {f"dilaton, constant {k}": np.array([sum((n + k) * x for n, x in pieces[a])
                                               for a in OFF]).conj() for k in (-6, -4, -1, 0, 4)}
    for name, mon in {"hidden mass 8 21 26": (8, 21, 26), "hidden mass 8 22 25": (8, 22, 25)
                      }.items():
        f = np.array([(i in mon) / 3 / z[i] for i in on])
        src[name] = jac.conj() @ f
        out[name + ": |F|^2 left / |F|^2"] = float(np.linalg.norm(
            f + jac.T @ np.linalg.solve(m, -src[name]))**2 / np.linalg.norm(f)**2)
    for name, x in src.items():
        phi = np.linalg.solve(m, -x)
        out[name + ": sum over terms of |phi_a term|, per unit coefficient"] = float(sum(
            abs(p * y) for p, a in zip(phi, OFF, strict=True) for _, y in pieces[a]))
    return out


def runaway(c3):
    """Added after the rule. Part of dW_condensate / ds along the directions that F = D = 0 leave
    free. m_h = m1 (8 21 26) + m2 (8 22 25), share x = m1 / m_h. Sum |F|^2 / (3 m^2 M_P^2)."""
    from e6_v18_family import S, T
    v3 = c3["verdict"]
    on, v = v3["supports"], np.array(v3["vevs"])
    z = v * np.exp(1j * np.array(v3["phases"]))
    kappa2 = v3["draws"][0]["g_st"]**2 / 4
    jac = np.zeros((4, len(on)), complex)
    for f, (re, im) in c3["W"]:
        a, rest = [i for i in f if i in OFF], [i for i in f if i not in OFF]
        if len(a) == 1 and all(i in on for i in rest):
            j = [on.index(i) for i in rest]
            jac[OFF.index(a[0]), j] += (re + 1j * im) * np.prod(z[j]) / z[j] * (
                G_ST if len(f) == 5 else 1)
    gauge = (T.q[[S[i] for i in on]] * z[:, None]).T.astype(complex)
    # free directions: jac . dz = 0 and orthogonal to the gauge orbits
    u, s, vh = np.linalg.svd(np.r_[jac / np.linalg.norm(jac, axis=1)[:, None],
                                   gauge.conj() / np.linalg.norm(gauge, axis=1).max()])
    rank = int((s > 1e-7).sum())
    free = vh[rank:].conj().T
    f1, f2 = (np.array([(i in m) / 3 for i in on]) / z for m in ((8, 21, 26), (8, 22, 25)))
    g1, g2 = f1 @ free, f2 @ free
    x = -np.vdot(g1 - g2, g2) / np.vdot(g1 - g2, g1 - g2)

    def size(g):
        return float(np.linalg.norm(g)**2 / kappa2 / 3)
    k_s = float(np.linalg.norm(z.conj() @ free)**2 * kappa2 / 3)
    return {"free directions": len(on) - rank, "singular values": s, "kappa^2": kappa2,
            "only 8 21 26": size(g1), "only 8 22 25": size(g2), "best share x": complex(x),
            "at the best share": size(x * g1 + (1 - x) * g2), "from K_s W alone": k_s}


def main(path):
    from e6_s5c_soft_masses import EX, NAMES, SECTOR, N, Run, draws
    c = json.loads(Path(path).read_text())
    c3 = c["candidate 3"]
    out = {"masses": masses()}
    bad = max(abs(x["numerical"] - x["formula"]) for x in out["masses"].values())
    print("largest difference of the fermion masses", bad, flush=True)
    assert bad < 1e-4
    out["same 17 vevs at points 1, 2, 3"] = all(
        c[f"candidate {i}"]["verdict"]["supports"] == c3["verdict"]["supports"] for i in (1, 2))
    out["allowed"], out["zero modes of plane 1 in the Kahler term"] = allowed(
        c3["verdict"]["supports"])
    out["off fields"] = off_fields(c3)
    out["added after the rule: gradient along the free directions"] = {
        i: runaway(c[f"candidate {i}"]) for i in (1, 2, 3)}

    def show(x):
        return [x.real, x.imag] if isinstance(x, complex) else np.asarray(x).tolist()
    print(json.dumps(out, default=show, indent=1), flush=True)
    import e6_high_scale as hs
    import e6_v18_forces as vf
    from e6_s5c_soft_forces import Forces
    old = json.loads((OUT.parent / "e6_s5c_soft_masses.json").read_text())
    for k, v in old["orders"]["sectors a of Q, u, e, d, L"].items():
        SECTOR[k] = float(np.mean(np.array(v) % 2))
    vf.content(0)
    d = c3["verdict"]["draws"][0]
    run = Run(d["g_st"], 5.27e17 * d["g_st"] / d["m_S"], hs.FULL[0])
    big, forces = old["F of the dilaton from the condensate"], Forces()
    same = draws(forces, run, big, names=("dilaton",))["dilaton"]["A"]["pass, by draw of the pairs"]
    out["part 1 reproduced"] = bool(np.allclose(
        same, old["mechanisms"]["dilaton"]["A"]["pass, by draw of the pairs"]))
    print("part 1 reproduced", out["part 1 reproduced"], flush=True)
    out["draws"] = {}
    for name, (lo, hi) in LAMBDA.items():
        for seed in (5, 6):
            rng = np.random.default_rng(100 + seed)
            lam = {k: np.exp(rng.uniform(math.log(lo), math.log(hi), N)
                             + 2j * math.pi * rng.random(N)) for k in EX}
            r = draws(forces, run, big, seed=seed, names=NAMES, lam=lam)
            out["draws"][f"{name}, seed {seed}"] = r
            for k, v in r.items():
                print(name, seed, k, *(np.round(100 * v[x]["pass, by draw of the pairs"], 3)
                                       for x in "AB"), "tachyons", round(v["tachyons, A"], 3),
                      round(v["tachyons, B"], 3), flush=True)
    OUT.write_text(json.dumps(out, default=show) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
