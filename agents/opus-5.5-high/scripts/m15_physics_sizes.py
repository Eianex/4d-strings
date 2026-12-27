# ruff: noqa: E501
r"""Sizes at the stored zeros of M15 = 3D9BBDB6B447 of the couplings that let the extra pair (X, Xb) of quark doublets decay and exchange protons for leptons (task m15-physics).

W, class 2:   X L d,   X Q Q H_d / M,   Xb u d H_u / M.        K, class 0:   u d d / M,   Q d L / M  (they enter W times m_S / M).
Size of an entry: the largest product of vevs of the point allowed by the charges, times 2.5^(degree - 3) (m13_point.largest); in K vevs and conjugate vevs may both enter.  A coefficient between 0.5 and 2 and a
phase are drawn for every entry (products above 1, where the series is not under control, are set to 1), then everything is projected on the light states (null vectors of the masses from W) and turned to the basis of the quark masses.  ORDERS OF MAGNITUDE; the values depend on the vevs of a
zero with drawn coefficients.  That the couplings are allowed does not.
Amplitudes, GeV^-2, with m = m_S for the scalar of X:  A1 = (X L d) (X Q Q H_d)* v_d / (M m^2),  A2 = (X L d) (Xb u d H_u) v_u / (M m^2) (needs the mixing of X and Xb, of size m^2).
Rate: m_p / 32 pi (1 - m_K^2 / m_p^2)^2 (W0 A)^2 with W0 = 0.1 GeV^2.  M = 5.27e17 GeV sqrt(4 pi / x), x the common 1/alpha of the point.
Run: python FILE LABELS.pkl OUT.json DRAWS      (labels from relations3_labels.py)
"""

import itertools
import json
import sys
from pathlib import Path

import numpy as np
from generic_count_lib import Model, inside, reduce
from m13_point import GROW, largest
from scipy.optimize import Bounds, LinearConstraint, milp

DATA = Path(__file__).resolve().parents[1] / "data"
PAIR = {"u": "ub", "d": "db", "L": "H", "H": "L", "Q": "Qb"}
YEAR, HBAR = 3.156e7, 6.582e-25


def kahler(m, on, logs, f, most=40):
    """As m13_point.largest for a term of K: class 0, vevs and conjugate vevs."""
    mod = np.array(m.mod)
    k, n = np.flatnonzero(mod > 0), len(on)
    x = np.array(m.x[on]).T.astype(float)
    a = np.zeros((len(mod), 2 * n + len(k)))
    a[:, :n], a[:, n : 2 * n] = x, -x
    a[k, 2 * n + np.arange(len(k))] = mod[k]
    r = -m.x[list(f)].sum(0).astype(float)
    s = milp(np.r_[-(logs + GROW), -(logs + GROW), np.zeros(len(k))], constraints=LinearConstraint(a, r, r), integrality=np.ones(2 * n + len(k)),
             bounds=Bounds(np.r_[np.zeros(2 * n), np.full(len(k), -1e4)], np.r_[np.full(2 * n, most), np.full(len(k), 1e4)]), options={"time_limit": 20})
    return None if s.x is None else (-s.fun, int(round(s.x[: 2 * n].sum())))


def points():
    """Every stored zero of M15 followed to degree 12: (name, vevs on, logarithms of the vevs, 1/alpha of the string x, m_S in GeV)."""
    z, t = (json.load(open(DATA / f"relations3_{k}.json")) for k in ("zero3d", "tune3d"))
    out = [(f"zero {i + 1}", z["on"], np.array(d["then"][-1]["vevs"])[:, 0], x, 3e3) for i, (d, x) in enumerate(zip(z["draws"], (1.35, 1.4, 4.3), strict=True))]     # x: relations3_point.py at 3 TeV
    return out + [(f"moved to the forces {i + 1}", t["on"], np.array(d["vevs"])[:, 0], d["forces"][1], d["m_S"]) for i, d in enumerate(t["points"])]


class Point:
    def __init__(self, labels, on, logs):
        self.m = m = Model(labels)
        self.on, self.logs, self.memo = [m.c.name.index(v) for v in on], np.array(logs), {}
        b = self.b = m.lattice(self.on)
        self.st = {}
        for j, t in enumerate(m.type):
            self.st.setdefault(t, {}).setdefault(reduce(b, m.x[j].tolist()), []).append(j)
        q = max(self.st["Q"].values(), key=len)
        self.g = {"Q": q, "X": next(v for v in self.st["Q"].values() if len(v) == 1), "Xb": next(iter(self.st["Qb"].values())), "u": next(iter(self.st["u"].values())), "e": max(self.st["e"].values(), key=len)}
        ok = lambda t, z: next(v for v in self.st[t].values() if inside(b, m.t - z - m.x[v[0]]))  # noqa: E731
        self.g["Hu"] = ok("H", m.x[q[0]] + m.x[self.g["u"][0]])
        self.g["Hd"] = next(v for v in self.st["L"].values() if inside(b, m.x[v[0]] + m.x[self.g["Hu"][0]]))
        self.g["d"] = ok("d", m.x[q[0]] + m.x[self.g["Hd"][0]])
        self.g["L"] = next(v for v in self.st["L"].values() if inside(b, m.t - 2 * m.x[v[0]] - 2 * m.x[self.g["Hu"][0]]))
        self.partner = {k: [j for v in self.st[PAIR[{"Hu": "H", "Hd": "L"}.get(k, k)]].values() if inside(b, m.t - m.x[self.g[k][0]] - m.x[v[0]]) for j in v] for k in ("d", "L", "Hu", "Hd")}

    def size(self, f, kah=False):
        key = kah, tuple(sorted((*self.m.x[j].tolist(), *self.m.c.r[j].tolist()) for j in f))
        if key not in self.memo:
            self.memo[key] = kahler(self.m, self.on, self.logs, f) if kah else largest(self.m, self.on, self.logs, f)
        return self.memo[key]

    def tensor(self, kinds, rng, kah=False):
        sh = [self.g[k] for k in kinds]
        out = np.zeros([len(s) for s in sh], complex)
        for ix in itertools.product(*(range(len(s)) for s in sh)):
            v = self.size([s[i] for s, i in zip(sh, ix, strict=True)], kah)
            if v:
                out[ix] = min(np.exp(v[0]), 1.0) * rng.uniform(0.5, 2) * np.exp(2j * np.pi * rng.random())
        return out

    def light(self, k, rng):
        """Orthonormal light states of kind k (rows: fields)."""
        a = np.array([[0 if (v := self.size([i, j])) is None else np.exp(v[0]) * rng.uniform(0.5, 2) * np.exp(2j * np.pi * rng.random()) for j in self.partner[k]] for i in self.g[k]], complex).reshape(len(self.g[k]), -1)
        u, w, _ = np.linalg.svd(a, full_matrices=True)
        return u[:, int((w > 1e-13).sum()) :].conj()


def years(a):
    g = 0.938 / 32 / np.pi * (1 - (0.494 / 0.938) ** 2) ** 2 * (0.1 * a) ** 2
    return HBAR / g / YEAR


def one(p, seed, x, ms=3e3):
    rng = np.random.default_rng(seed)
    n = {k: p.light(k, rng) for k in ("d", "L", "Hu", "Hd")}
    assert n["d"].shape[1] == n["L"].shape[1] == 3 and n["Hu"].shape[1] == n["Hd"].shape[1] == 1, {k: v.shape for k, v in n.items()}
    hu, hd = n["Hu"][:, 0], n["Hd"][:, 0]
    yu = p.tensor(("Q", "u", "Hu"), rng) @ hu
    yd = (p.tensor(("Q", "d", "Hd"), rng) @ hd) @ n["d"]
    vu, su, wu = np.linalg.svd(yu)
    vd, sd, wd = np.linalg.svd(yd)
    o = slice(None, None, -1)                                                 # lightest first
    qu, qd, ur, dr = vu.conj()[:, o], vd.conj()[:, o], wu.conj().T[:, o], n["d"] @ wd.conj().T[:, o]
    lam = np.einsum("lj,la,jb->ab", p.tensor(("X", "L", "d"), rng)[0], n["L"], dr)
    a = p.tensor(("X", "Q", "Q", "Hd"), rng)[0] @ hd
    a1 = np.einsum("ij,ia,jb->ab", a + a.T, qu, qd) / 2                         # u_a d_b
    a2 = np.einsum("ij,ia,jb->ab", p.tensor(("Xb", "u", "d", "Hu"), rng)[0] @ hu, ur, dr)
    beta = np.arctan(max(1.0, min(60.0, 163 / 2.4 * sd[0] / su[0])))           # from m_t / m_b at m_S
    big = 5.27e17 * np.sqrt(4 * np.pi / x)
    f = 1 / big / ms**2
    A = {}
    for name, w, v in (("A1", a1.conj(), 174 * np.cos(beta)), ("A2", a2, 174 * np.sin(beta))):
        nu = lambda j, k: np.linalg.norm(lam[:, j]) * abs(w[0, k]) * v * f  # noqa: E731, B023   any neutrino
        A[name] = {"K": max(nu(1, 0), nu(0, 1)), "pi": nu(0, 0)}
    best = {c: max(A[z][c] for z in A) for c in ("K", "pi")}
    kud = p.tensor(("u", "d", "d"), rng, True)
    kud = np.abs(np.einsum("ijk,ia,jb,kc->abc", kud - kud.transpose(0, 2, 1), ur, dr, dr))
    kql = np.abs(np.einsum("ijk,ia,jb,kc->abc", p.tensor(("Q", "d", "L"), rng, True), qd, dr, n["L"]))
    w = lambda z: float(f"{z:.1e}")  # noqa: E731
    r = ms / big
    return {"tan beta": w(np.tan(beta)), "string scale": w(big), "X L d: largest, for d, for s": [w(np.abs(lam).max()), w(np.linalg.norm(lam[:, 0])), w(np.linalg.norm(lam[:, 1]))], "X Q Q Hd: largest, u d, u s": [w(np.abs(a1).max()), w(abs(a1[0, 0])), w(abs(a1[0, 1]))],
            "Xb u d Hu: largest, u d, u s": [w(np.abs(a2).max()), w(abs(a2[0, 0])), w(abs(a2[0, 1]))], "amplitude K, pi": [w(best["K"]), w(best["pi"])], "years, p to nu K, nu pi": [w(years(best["K"])), w(years(best["pi"]))],
            "life of the scalar X, s": w(HBAR / (np.sum(np.abs(lam) ** 2) * ms / 16 / np.pi)),
            "K: udd largest, uds; QdL largest, first two families": [w(kud.max()), w(kud[0, 0, 1]), w(kql.max()), w(kql[:2, :2].max())],
            "lambda'' uds, lambda' first two, product, from K": [w(kud[0, 0, 1] * r), w(kql[:2, :2].max() * r), w(kud[0, 0, 1] * kql[:2, :2].max() * r * r)]}


def main(labels, out, draws):
    res = {"key": "3D9BBDB6B447", "points": []}
    for name, on, logs, x, ms in points():
        p = Point(labels, on, logs)
        rows = [one(p, s, x, ms) for s in range(int(draws))]
        al = [p.size([p.g["X"][0], i, j]) for i in p.g["L"] for j in p.g["d"]]
        o = {"point": name, "x": x, "m_S": ms, "degree of X L d, least": min(v[1] + 1 for v in al if v), "rows": rows}
        for k in rows[0]:
            v = np.array([np.atleast_1d(r[k]) for r in rows], float)
            o[k] = {"median": [float(f"{x:.1e}") for x in np.median(v, 0)], "least": v.min(0).tolist(), "most": v.max(0).tolist()}
            print(name, k, o[k], flush=True)
        res["points"].append(o)
        json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
