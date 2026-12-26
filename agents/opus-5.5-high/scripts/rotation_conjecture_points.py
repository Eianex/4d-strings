# ruff: noqa: E501
"""Frame test at a stored numerical point: is there a hidden rotation with every monomial of W off?

Own code for task rotation-conjecture.  Input: a certificate written by b565_degree9_check.py
(field names, root operators, monomials, point).  Two searches:
  K  unitary hidden rotations (they keep D = 0);
  G  complex hidden rotations (they keep F = 0 and the holomorphic invariants only).
Method: least squares on all monomials over the compact group, from random starts; then the small
components are taken as a guess of the support, and Newton solves "these components are zero"
exactly (unitary first, complex if the unitary one fails).  A frame counts only if, after the
Newton step, the components are below 1e-13 of the largest and no monomial keeps all its factors.

    python rotation_conjecture_points.py CERT.json.gz STARTS SEED OUT.json
"""
import gzip
import json
import sys
import time

import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares


def load(path):
    d = json.load(gzip.open(path))
    n = len(d["fields"])
    v = np.array([complex(float(a), float(b)) for a, b in next(iter(d["points"].values()))["v"]])
    gens, simple = [], []
    for r in d["roots"]:
        e = np.zeros((n, n))
        for i, j, c in r:
            e[i, j] = c
        f = e.T
        gens += [e - f, 1j * (e + f)]
        simple.append(1j * (e @ f - f @ e))
    gens = [g.astype(complex) for g in gens]
    # Cartan directions: keep an independent set
    flat = []
    for h in simple:
        trial = [*flat, np.diag(h).imag]
        if np.linalg.matrix_rank(np.array(trial)) == len(trial):
            flat.append(np.diag(h).imag)
            gens.append(h)
    ex = d["W"]["exponents"]
    width = max(sum(e for _, e in m) for m in ex)
    idx = np.full((len(ex), width), n)  # n = a slot that is always 1
    for k, m in enumerate(ex):
        flatm = [i for i, e in m for _ in range(e)]
        idx[k, : len(flatm)] = flatm
    moved = np.zeros(n, bool)
    for g in gens:
        moved |= (abs(g) > 0).any(axis=0) | (abs(g) > 0).any(axis=1)
    return d, v, gens, idx, moved


def monomials(v, idx):
    return np.prod(np.append(v, 1.0)[idx], axis=1)


def count_on(v, idx, tol):
    z = np.append(abs(v) > tol * abs(v).max(), True)
    return int(z[idx].all(axis=1).sum())


def rot(theta, gens):
    return expm(sum(t * g for t, g in zip(theta, gens, strict=True)))


def snap(v, gens, zero, cplx, steps=60):
    """Newton: make the components `zero` vanish with a rotation near the identity."""
    g = gens + [1j * x for x in gens] if cplx else gens
    for _ in range(steps):
        r = v[zero]
        if abs(r).max() < 1e-15 * abs(v).max():
            return v, True
        jac = np.array([(x @ v)[zero] for x in g]).T
        a = np.vstack([jac.real, jac.imag])
        b = -np.concatenate([r.real, r.imag])
        th = np.linalg.lstsq(a, b, rcond=1e-10)[0]
        if np.linalg.norm(th) > 0.5:
            th *= 0.5 / np.linalg.norm(th)
        v = rot(th, g) @ v
        if abs(v).max() > 1e3:
            return v, False
    return v, bool(abs(v[zero]).max() < 1e-13 * abs(v).max())


def main(path, starts, seed, out):
    d, v0, gens, idx, moved = load(path)
    rng = np.random.default_rng(int(seed))
    scale = np.sqrt((abs(v0[abs(v0) > 0]) ** 2).mean())
    deg = (idx < len(v0)).sum(axis=1)
    wt = scale ** (-deg.astype(float))
    print(f"{d['model']} class {d['class']}: {len(v0)} fields, {len(idx)} monomials, {len(gens)} compact generators")
    print(f"as stored: {count_on(v0, idx, 0)} monomials on, {int((abs(v0) > 0).sum())} fields on")
    best, log = None, []
    t0 = time.time()
    for s in range(int(starts)):
        k0 = rot(rng.normal(size=len(gens)) * (0 if s == 0 else 2.0), gens)
        v = k0 @ v0
        for _ in range(6):
            def res(th, v=v):
                m = monomials(rot(th, gens) @ v, idx) * wt
                return np.concatenate([m.real, m.imag])
            r = least_squares(res, np.zeros(len(gens)), method="trf", x_scale=1.0, max_nfev=60)
            v = rot(r.x, gens) @ v
            if np.linalg.norm(r.x) < 1e-9:
                break
        cost = float((abs(monomials(v, idx) * wt) ** 2).sum())
        found = None
        small = np.sort(abs(v[moved & (abs(v) > 0)]) / abs(v).max())
        cuts = sorted({float(np.sqrt(a * b)) for a, b in zip(small[:-1], small[1:], strict=True) if b > 30 * a})
        for cut in cuts:
            zero = np.flatnonzero(moved & (abs(v) < cut * abs(v).max()) & (abs(v) > 0))
            for cplx in (False, True):
                w, ok = snap(v.copy(), gens, zero, cplx)
                if not ok:
                    continue
                w[abs(w) < 1e-13 * abs(w).max()] = 0
                on = count_on(w, idx, 0)
                rec = {"start": s, "cut": cut, "complex": cplx, "zeroed": len(zero), "fields_on": int((abs(w) > 0).sum()), "monomials_on": on}
                log.append(rec)
                if on == 0 and (found is None or (found["complex"] and not cplx)):
                    found = rec | {"v": [[float(z.real), float(z.imag)] for z in w]}
        print(f"start {s}: cost {cost:.2e}, cuts {len(cuts)}, frame with no monomial on: "
              f"{'none' if found is None else ('complex' if found['complex'] else 'unitary')}, {time.time() - t0:.0f} s", flush=True)
        if found and (best is None or (best["complex"] and not found["complex"])):
            best = found
            if not best["complex"]:
                break
    json.dump({"certificate": path.split("/")[-1], "starts": int(starts), "seed": int(seed), "best": best, "log": log}, open(out, "w"), indent=1)
    if best:
        print(f"RESULT: {'complex' if best['complex'] else 'unitary'} frame, {best['fields_on']} fields on, 0 of {len(idx)} monomials on")
    else:
        print("RESULT: no frame found (not conclusive)")


if __name__ == "__main__":
    main(*sys.argv[1:])
