# ruff: noqa: E501, E741
r"""D = 4, half turn of the three right planes at the right points D4 + A1^2 (one extra shift T) and A1^6 (two): can the twisted matter change the number of copies?  (task origin-22).

T = (s; t) is a shift of order 2 of the lattice at the D6 point, t = (1/2, 1/2, 0^4) (and (0, 0, 1/2, 1/2, 0, 0)):  the new Narain lattice {p.T whole} + {the same + T} has the smaller right root lattice.
In the common Cartan frame the half turn is u = (0, 1/2, 0, 1/2, 0, 1/2), so that u.t = 1/4.  Conditions: s of order 2, s^2 = 1/2 mod 1, s1.s2 whole, v.s = 1/4 mod 1, 2 v^2 whole.
Twisted copies expected: sqrt(2^6 / det) = 4, 2, 1.   Fixed seed; a sample, not a list.
Run: python FILE NUMBER_OF_T TRIES SEED OUT.json NAME ... | python FILE show OUT.json
"""
import json
import sys
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from origin22_half import TOL, Model, anomaly, factors, frames, net, shifts, summary

UG, TT = np.array([0, .5, 0, .5, 0, .5]), np.array([[.5, .5, 0, 0, 0, 0], [0, 0, .5, .5, 0, 0]])


def whole(x):
    return abs(x - round(x)) < TOL


def halves(L, k, rng):
    """k vectors s of (1/2) L with the conditions."""
    out = []
    for _ in range(4000):
        x = rng.integers(-1, 2, size=len(L.L)) * (rng.random(len(L.L)) < rng.choice([.1, .3, .6]))
        s = x @ L.L / 2
        if whole(s @ s - .5) and all(whole(s @ o) for o in out):
            out.append(s)
            if len(out) == k:
                return out
    return None


def model(L, v, S):
    f0 = np.zeros(4)
    return Model(L, [(v, UG, np.r_[0, np.full(3, .5)])] + [(s, TT[i], f0) for i, s in enumerate(S)], [4] + [2] * len(S))


def families(F, fac):
    """Net number of 10 (minus conjugates) for every SU(5) and of (3, 2) for every pair SU(3) x SU(2), whatever the other charges:  {name: [numbers]}, absolute values."""
    w, out = np.array([x for _, x in F]), {}
    lab = [(n, np.round(w @ S.T).astype(int)) for n, S in fac]
    for i, (n, d) in enumerate(lab):
        if n == "A4":
            out.setdefault("SU(5)", []).append(abs(int((d == [0, 1, 0, 0]).all(1).sum() - (d == [0, 0, 1, 0]).all(1).sum())))
        if n == "A2":
            for m, e in lab[i + 1:] + lab[:i]:
                if m == "A1":
                    x = e[:, 0] == 1
                    out.setdefault("SU(3)xSU(2)", []).append(abs(int((x & (d == [1, 0]).all(1)).sum() - (x & (d == [0, 1]).all(1)).sum())))
    return out


def scan(k, tries, seed, path, names):
    rng, out = np.random.default_rng(seed), []
    for name in names:
        for L in frames(name, 2).values():
            c, seen = Counter(), set()
            for t in range(tries):
                S = halves(L, k, rng)
                if S is None:
                    continue
                c["T"] += 1
                R = L.roots[[all(whole(a @ s) for s in S) for a in L.roots]]
                hit = 0
                for v, _ in shifts(SimpleNamespace(roots=R, L=L.L), tries=60, seed=seed + 1000 * t):
                    if not whole(2 * v @ v) or any(not whole(v @ s - .25) for s in S):
                        continue
                    c["matched"] += 1
                    hit += 1
                    if hit > 6:
                        break
                    M = model(L, v, S)
                    if any(x[5] < -TOL for a in np.ndindex(*M.ord) if a[0] == 2 for x in M.sector(a)):
                        c["tachyon"] += 1
                        continue
                    s = summary(M)
                    assert not s["tachyons"], s["tachyons"]
                    c["good"] += 1
                    F, n = s["fermions"], net(s["fermions"])
                    if s["neutral"] != [0, 0]:
                        c["neutral"] += 1
                        continue
                    mult = sorted(Counter(n.values()).items())
                    ro = np.unique(np.round(np.array([w for a, w in s["vec"]]), 6), axis=0) if s["vec"] else []
                    fac = factors(ro)
                    g, fam = "+".join(x for x, _ in fac), families(F, fac)
                    key = g, len(F), len(s["scalars"]), str(mult), str(fam)
                    if key in seen:
                        continue
                    seen.add(key)
                    out.append({"lattice": name, "roots": len(L.roots), "v": v.round(9).tolist(), "T": [x.tolist() for x in S], "frame": L.f.tolist(), "group": g, "weyl": len(F),
                                "scalars": len(s["scalars"]), "copies": mult, "families": fam, "anomaly": anomaly(F)[0]})
                    print("  ", name, len(L.roots), g, len(F), len(s["scalars"]), mult, fam, f"{anomaly(F)[0]:.0e}", flush=True)
            print(name, len(L.roots), dict(c), flush=True)
            Path(path).write_text(json.dumps(out))


def show(path):
    from origin21_quarter import niemeier
    from origin22_half import Left
    D = json.loads(Path(path).read_text())
    for k, name in ((1, "D4 + A1^2"), (2, "A1^6")):
        E = [r for r in D if len(r["T"]) == k]
        print(name, "spectra", len(E), "| net copies of one weight that occur", sorted({a for r in E for a, _ in r["copies"]}), "| largest anomaly", max(r["anomaly"] for r in E),
              "| net families of SU(5)", sorted(x for r in E for x in r["families"].get("SU(5)", [])))
    for r in D:
        if 3 not in r["families"].get("SU(5)", []):
            continue
        M = model(Left(niemeier(r["lattice"])[0], np.array(r["frame"])), np.array(r["v"]), [np.array(x) for x in r["T"]])
        s = summary(M)
        print(r["lattice"], r["group"], "tachyons", s["tachyons"], "neutral", s["neutral"], "weyl", len(s["fermions"]), "scalars", len(s["scalars"]))
        w, sec = np.array([x for _, x in s["fermions"]]), [a[0] for a, _ in s["fermions"]]
        S = next(S for n, S in factors(np.unique(np.round(np.array([x for _, x in s["vec"]]), 6), axis=0)) if n == "A4")
        d = np.round(w @ S.T).astype(int)
        for lab, n in (([0, 1, 0, 0], "10"), ([0, 0, 1, 0], "10bar"), ([0, 0, 0, 1], "5bar"), ([1, 0, 0, 0], "5")):
            print("   ", n, "by power of g", dict(Counter(sec[i] for i in np.flatnonzero((d == lab).all(1)))))


if __name__ == "__main__" and sys.argv[1] == "show":
    show(sys.argv[2])
elif __name__ == "__main__":
    scan(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5:])
