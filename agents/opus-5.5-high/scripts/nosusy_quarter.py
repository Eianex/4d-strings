# ruff: noqa: E501, E741
r"""D = 4, right turn (1/4, 1/4, 1/2) without supersymmetry: spectra by enumeration  (task nosusy-quarter).

Narain lattice {(w_L; y)}: N Niemeier contains D2, w_L = projection orthogonal to it, y in D6* of the same class.   The turn is the Weyl element [2][2][1][1] (four negative cycles) of D6, eigenvalues (i, -i)^2 (-1)^2;
it is inner, and in the Cartan where it is diagonal it is the shift u = (0, 0, 1/2, 1/2, 1/4, 1/4).  On the fermions s = (0; 1/4, 1/4, 1/2).
    g = e(v.w) x (u; s), order 4;     h = e(d.w) x (-1)^F, order 2 (without h one supersymmetry is always left: one of the four gravitino phases is 0 for both lifts);
    right points: D6;  D4 + A1^2 with T = (s; t), t = (1/2, 0, 1/2, 0, 0, 0);  A3^2 with t = (1/2, 0, 1/2, 0, 1/2, 0).   These three are all (nosusy_quarter_test.py).
Conditions: 2 v^2 whole, d^2 whole, d.v whole, 2 d in L;  no root with v.w = 1/2 (no scalar of the plane that makes half a turn).
Run: python FILE scan OUT.json TRIES_V TRIES_D NAME ... | python FILE show OUT.json
"""
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from origin22_half import TOL, Model, anomaly, factors, frames, net, shifts, summary

U = np.array([0, 0, .5, .5, .25, .25])
S = np.array([0, .25, .25, .5])
T4 = {"D4+A1^2": np.array([.5, 0, .5, 0, 0, 0]), "A3^2": np.array([.5, 0, .5, 0, .5, 0])}


def model(L, v, d, extra=()):
    """extra: list of (left shift, name of the right point)."""
    z = np.zeros(4)
    return Model(L, [(v, U, S), (d, np.zeros(6), np.r_[1., 0, 0, 0])] + [(s, T4[n], z) for s, n in extra], [4, 2] + [2] * len(extra))


def whole(x):
    return abs(x - round(x)) < TOL


def halves(L, v, tries, rng):
    """d = x/2, x in L, reduced with roots; d^2 whole and at least 2, d.v whole."""
    out = {}
    for _ in range(tries):
        x = rng.integers(0, 2, size=len(L.L)) @ L.L
        while True:
            m = L.roots @ x
            i = int(m.argmax())
            if m[i] <= 2 + TOL:
                break
            x = x - 2 * L.roots[i] * max(1, round(m[i] / 4))
        d = x / 2
        if whole(d @ d) and d @ d > 1.5 and whole(d @ v):
            out[tuple(np.round(np.sort(np.abs(L.roots @ d)), 3)), round(d @ d)] = d
    return list(out.values())


def lattice_check(M):
    """The bosonised spectrum is a lattice (22 left + 6 + 4 right): integral products and determinant one.  Generators: weights of the light states of all sectors and the neutral lattice."""
    p = np.array([np.r_[x[0], x[1], x[2]] for s in M.light().values() for x in s])
    sg = np.r_[np.ones(p.shape[1] - 10), -np.ones(10)]
    G = (p * sg) @ p.T
    return np.abs(2 * G - np.round(2 * G)).max(), len(p)


def supercurrent(point="D6"):
    """The vectors (y; r) of norm 3 of the right supercurrent; equal weights (at A3^2 half of them are listed twice).
    Cartan of D6 and D4 + A1^2: psi_1, psi_2 with the axes (2, 4; 5, 6), psi_3 with the axes 1, 3.   A3^2: psi_1 with (1, 3; 5), psi_2 with (2, 4; 6), the two real parts of psi_3 with (1, 3) and (2, 4)."""
    e, out = np.eye(10), []
    ax = [(7, 4, 0, 2), (8, 5, 1, 3)] if point == "A3^2" else [(7, 4, 1, 3), (8, 5, 1, 3)]
    for p, b, i, j in ax:
        for a, z in ((i, -1), (j, 1)):
            out += [x * e[a] + t * (e[p] + z * e[b]) for x in (1, -1) for t in (1, -1)] * (2 if point == "A3^2" else 1)
    third = [(0, 2), (1, 3)] if point == "A3^2" else [(0, 2)]
    return np.array(out + [x * e[i] + y * e[j] + z * e[9] for i, j in third for x in (1, -1) for y in (1, -1) for z in (1, -1)])


FS = supercurrent()
FA = supercurrent("A3^2")


def current(M):
    """Supercurrent in the Cartan of the string."""
    return FA if any(np.abs(x[1] - T4["A3^2"]).max() < 1e-6 for x in M.sh[2:]) else FS


def scalars(M):
    """Massless charged scalars [(sector, w, (u; r))], particle and antiparticle."""
    return [(a, w, np.r_[u, r]) for a, s in M.light().items() for w, u, r, b, el, er, _ in s if b and abs(er) < TOL and el > -.5 and abs(r[0]) < .5]


def cubic(sc, F=None):
    """Triples of massless scalars with a cubic coupling at tree level: w1 + w2 + w3 = 0 and k1 + k2 + k3 = - f.  Returns {sectors: number}."""
    if not sc:
        return {}
    w, k = np.array([x[1] for x in sc]), np.array([x[2] for x in sc])
    sec = [f"{x[0][0]}{x[0][1]}" for x in sc]
    out = Counter()
    G, K = w @ w.T, k @ k.T
    for i in range(len(sc)):
        for j in np.flatnonzero(np.abs(G[i] + 1) < 1e-6):
            if j <= i or abs(K[i, j]) > 1e-6:                          # norms 1, 1, 1 and f^2 = 3: the three k are orthogonal
                continue
            z = np.flatnonzero((np.abs(w + w[i] + w[j]).max(1) < 1e-5) & (np.arange(len(sc)) > j))
            for t in z:
                if (np.abs((FS if F is None else F) + k[i] + k[j] + k[t]).max(1) < 1e-5).any():
                    out["+".join(sorted((sec[i], sec[j], sec[t])))] += 1
    return dict(out)


def content(s):
    """[(factor, {(Dynkin labels, power of g): left-handed minus right-handed})]."""
    q, sec = np.array([w for _, w in s["fermions"]]), [a[0] for a, _ in s["fermions"]]
    R = np.unique(np.round(np.array([w for _, w in s["vec"]]), 6), axis=0)
    out = []
    for n, X in factors(R):
        d = np.round(q @ X.T).astype(int)
        c = Counter((tuple(int(y) for y in x), a) for x, a in zip(d, sec, strict=True) if (x >= 0).all() and x.any())
        out.append((n, dict(c)))
    return out


def row(name, L, v, d, extra=()):
    M = model(L, v, d, extra)
    for a in np.ndindex(*M.ord):
        if a[1] == 1 and a[0] % 4 == 0 and any(x[5] < -TOL for x in M.sector(a)):
            return None
    s = summary(M)
    assert not s["tachyons"], s["tachyons"]
    F = s["fermions"]
    n = net(F)
    R = np.unique(np.round(np.array([w for _, w in s["vec"]]), 6), axis=0) if s["vec"] else np.zeros((0, L.L.shape[1]))
    return {"lattice": name, "roots": len(L.roots), "v": v.tolist(), "d": d.tolist(), "frame": L.f.tolist(), "T": [[x.tolist(), k] for x, k in extra], "group": "+".join(x for x, _ in factors(R)), "weyl": len(F),
            "scalars": dict(Counter(f"{a[0]}{a[1]}" for a, _ in s["scalars"])), "neutral": s["neutral"], "net": sum(n.values()), "copies": sorted(Counter(n.values()).items()), "anomaly": anomaly(F)[0], "cubic": cubic(scalars(M), current(M))}, s


def scan(path, tv, td, names):
    out = []
    for name in names:
        for L in frames(name, 2).values():
            c, seen, rng = Counter(), set(), np.random.default_rng(0)
            for v, _ in shifts(L, tries=tv):
                if not whole(2 * v @ v):
                    continue
                c["v"] += 1
                for d in halves(L, v, td, rng):
                    c["d"] += 1
                    r = row(name, L, v, d)
                    if r is None:
                        c["tachyon"] += 1
                        continue
                    r, s = r
                    k = r["group"], r["weyl"], str(r["scalars"]), str(r["copies"])
                    if k in seen:
                        continue
                    seen.add(k)
                    out.append(r)
                    print("  ", r["group"], "weyl", r["weyl"], "scalars", r["scalars"], "neutral", r["neutral"], "copies", r["copies"], f"{r['anomaly']:.0e}", "cubic", r["cubic"], flush=True)
            print(name, len(L.roots), dict(c), flush=True)
            Path(path).write_text(json.dumps(out))


if __name__ == "__main__" and sys.argv[1] == "scan":
    scan(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5:])
