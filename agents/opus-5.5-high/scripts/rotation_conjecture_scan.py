# ruff: noqa: E501
"""Random small models, to try to falsify the written theorems of the rotation-conjecture report.

One SU(2), one U(1)_A, a Z_m rule; doublets, singlets and (optionally) one triplet.  All invariants
of W type from degree DMIN to DMAX by linear algebra, random real coefficients, vacua by least squares
(W = dW = 0 and all D terms), then the frame tests:
  unitary frames  each on doublet direction with its orthogonal complement (with a triplet: least squares on SU(2) and a Newton snap);
  complex frames  every ordered pair of distinct on doublet directions (doublet models only).
Modes:  nofi  xi = 0 and |v| = 1 imposed (theorem A: a unitary frame must exist)
        fi    xi = -1 (theorem C: a complex frame must exist; a unitary one need not)
A vacuum is "outside" the hypotheses if some invariant of W type of degree 2 or DMAX+1, DMAX+2 does not
vanish there: W cut at DMAX does not see it, and the theorems ask for all of them to vanish.

    python rotation_conjecture_scan.py MODE MODELS SEED DMAX OUT.json [DMIN, default 3]
"""
import itertools
import json
import sys
import time

import numpy as np
from rotation_conjecture_points import count_on, monomials, rot, snap
from scipy.optimize import least_squares

S2 = np.sqrt(2.0)


def build(rng, mode):
    m = int(rng.choice([2, 3, 4, 6, 8]))
    nd, ns = int(rng.integers(3, 5)), int(rng.integers(1, 3))
    nt = int(rng.integers(0, 2)) if mode == "nofi" else 0
    kinds = ["d"] * nd + ["s"] * ns + ["t"] * nt
    fields = [(k, int(rng.integers(-1, 3)) if mode == "fi" else int(rng.integers(-1, 2)), int(rng.integers(0, m))) for k in kinds]
    w = int(rng.integers(1, m))
    return m, w, fields


def layout(fields):
    comp, pos = [], 0  # (field, weight)
    slices = []
    for f, (k, _, _) in enumerate(fields):
        ws = {"d": (1, -1), "s": (0,), "t": (2, 0, -2)}[k]
        slices.append(slice(pos, pos + len(ws)))
        comp += [(f, x) for x in ws]
        pos += len(ws)
    return comp, slices


def invariants(m, w, fields, dmax, dmin=3):
    comp, slices = layout(fields)
    n = len(comp)
    out = []
    for deg in range(dmin, dmax + 1):
        for mult in itertools.product(range(deg + 1), repeat=len(fields)):
            if sum(mult) != deg or sum(a * f[1] for a, f in zip(mult, fields, strict=True)) != 0:
                continue
            if (sum(a * f[2] for a, f in zip(mult, fields, strict=True)) - w) % m:
                continue
            per = []
            for a, sl in zip(mult, slices, strict=True):
                idx = range(sl.start, sl.stop)
                per.append(list(itertools.combinations_with_replacement(idx, a)))
            mons = []
            for combo in itertools.product(*per):
                e = np.zeros(n, int)
                for part in combo:
                    for i in part:
                        e[i] += 1
                if sum(e[i] * comp[i][1] for i in range(n)) == 0:
                    mons.append(tuple(e))
            if not mons:
                continue
            rows = {}
            for j, e in enumerate(mons):
                for sl, (k, _, _) in zip(slices, fields, strict=True):
                    steps = {"d": [(0, 1, 1.0)], "t": [(0, 1, S2), (1, 2, S2)], "s": []}[k]
                    for hi, lo, c in steps:  # derivation: c * v_lo d/dv_hi
                        if e[sl.start + hi]:
                            t = list(e)
                            t[sl.start + hi] -= 1
                            t[sl.start + lo] += 1
                            rows.setdefault(tuple(t), {})
                            rows[tuple(t)][j] = rows[tuple(t)].get(j, 0.0) + c * e[sl.start + hi]
            mat = np.zeros((len(rows), len(mons)))
            for i, r in enumerate(rows.values()):
                for j, c in r.items():
                    mat[i, j] = c
            if len(rows):
                _, s, vt = np.linalg.svd(mat)
                rank = int((s > 1e-9).sum())
                null = vt[rank:]
            else:
                null = np.eye(len(mons))
            for vec in null:
                out.append([(e, c) for e, c in zip(mons, vec, strict=True) if abs(c) > 1e-10])
    return out, comp, slices


def generators(fields, slices, n):
    e = np.zeros((n, n))
    for sl, (k, _, _) in zip(slices, fields, strict=True):
        if k == "d":
            e[sl.start, sl.start + 1] = 1
        if k == "t":
            e[sl.start, sl.start + 1] = e[sl.start + 1, sl.start + 2] = S2
    f = e.T
    return e, f, e @ f - f @ e


def one(rng, mode, dmax, dmin):
    m, w, fields = build(rng, mode)
    inv, comp, slices = invariants(m, w, fields, dmax, dmin)
    if not inv:
        return None
    n = len(comp)
    W = {}
    for terms in inv:
        c = rng.normal()
        for e, x in terms:
            W[e] = W.get(e, 0.0) + c * x
    exps = np.array(list(W), int)
    coef = np.array(list(W.values()))
    e, f, h = generators(fields, slices, n)
    herm = [e + f, 1j * (e - f), h]
    q = np.array([fields[fi][1] for fi, _ in comp], float)
    xi = -1.0 if mode == "fi" else 0.0
    idx = np.full((len(exps), int(exps.sum(axis=1).max())), n)
    for k, ex in enumerate(exps):
        flat = [i for i, a in enumerate(ex) for _ in range(a)]
        idx[k, : len(flat)] = flat
    dexp = [np.maximum(exps - np.eye(n, dtype=int)[i], 0) for i in range(n)]

    def res(u):
        v = u[:n] + 1j * u[n:]
        mon = np.prod(v[None, :] ** exps, axis=1)
        g = np.array([(coef * exps[:, i] * np.prod(v[None, :] ** dexp[i], axis=1)).sum() for i in range(n)])
        d = [float((v.conj() @ t @ v).real) for t in herm] + [float(q @ abs(v) ** 2) + xi]
        extra = [float(abs(v) @ abs(v)) - 1.0] if mode == "nofi" else []
        wv = (coef * mon).sum()
        return np.concatenate([g.real, g.imag, [wv.real, wv.imag], d, extra])

    gens = [(e - f).astype(complex), 1j * (e + f), 1j * h.astype(complex)]
    found = []
    wide = None
    for _ in range(6):
        r = least_squares(res, rng.normal(size=2 * n) * 0.7, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        if 2 * r.cost > 1e-22:
            continue
        v = r.x[:n] + 1j * r.x[n:]
        # a multiple root (a vev that should be zero) converges slowly: put small vevs to zero and solve again
        keep = abs(v) > 3e-3 * abs(v).max()
        if not keep.all():
            k2 = np.concatenate([keep, keep])

            def res0(u, k2=k2):
                full = np.zeros(2 * n)
                full[k2] = u
                return res(full)

            r0 = least_squares(res0, r.x[k2], method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
            if 2 * r0.cost > 1e-22:
                found.append("not polished")
                continue
            full = np.zeros(2 * n)
            full[k2] = r0.x
            v = full[:n] + 1j * full[n:]
        v[abs(v) < 1e-9 * abs(v).max()] = 0
        if count_on(v, idx, 0) == 0:
            found.append("plain")
            continue
        dbl = [sl for sl, (k, _, _) in zip(slices, fields, strict=True) if k == "d" and abs(v[sl]).max() > 0]
        dirs = []
        for sl in dbl:
            x = v[sl] / np.linalg.norm(v[sl])
            if all(abs(x[0] * y[1] - x[1] * y[0]) > 1e-7 for y in dirs):
                dirs.append(x)

        def frame(g, v=v):
            wv = v.copy()
            for sl, (k, _, _) in zip(slices, fields, strict=True):
                if k == "d":
                    wv[sl] = g @ v[sl]
            wv[abs(wv) < 1e-8 * abs(wv).max()] = 0
            return count_on(wv, idx, 0)

        # hypothesis of the theorems: EVERY invariant of W type vanishes, also below degree 3 and above DMAX
        if wide is None:
            wide = invariants(m, w, fields, dmax + 2, 2)[0]
        inside = True
        for terms in wide:
            vals = np.array([c * np.prod(v ** np.array(e)) for e, c in terms])
            inside &= bool(abs(vals.sum()) <= 1e-7 * max(abs(vals).sum(), 1e-300) or abs(vals).sum() < 1e-12)
        has_t = any(k == "t" for k, _, _ in fields)
        unitary = complex_ = False
        if not has_t:
            for x in dirs:
                g = np.array([x.conj(), [-x[1], x[0]]])
                unitary |= frame(g) == 0 or frame(g[::-1]) == 0
            for x, y in itertools.permutations(dirs, 2):
                complex_ |= frame(np.linalg.inv(np.array([x, y]).T)) == 0
        if not unitary and has_t:  # least squares on SU(2), then Newton on the small components
            for s in range(8):
                u = rot(rng.normal(size=3) * (0 if s == 0 else 2.0), gens) @ v
                for _ in range(5):
                    rr = least_squares(lambda th, u=u: np.concatenate([(z := monomials(rot(th, gens) @ u, idx)).real, z.imag]), np.zeros(3), max_nfev=80)
                    u = rot(rr.x, gens) @ u
                small = np.sort(abs(u[abs(u) > 0]) / abs(u).max())
                for a, b in zip(small[:-1], small[1:], strict=True):
                    if b > 30 * a:
                        zero = np.flatnonzero((abs(u) < np.sqrt(a * b) * abs(u).max()) & (abs(u) > 0))
                        t, ok = snap(u.copy(), gens, zero, False)
                        if ok:
                            t[abs(t) < 1e-12 * abs(t).max()] = 0
                            unitary |= count_on(t, idx, 0) == 0
                if unitary:
                    break
        found.append(("" if inside else "outside, ") + ("unitary" if unitary else "complex" if complex_ else "none"))
        if inside and (found[-1] == "none" or (mode == "nofi" and found[-1] != "unitary")):
            found[-1] = {"verdict": found[-1], "m": m, "w": w, "fields": fields, "v": [[z.real, z.imag] for z in v], "exps": exps.tolist(), "coef": coef.tolist(), "triplet": has_t}
    return {"invariants": len(inv), "monomials": len(exps), "found": found}


def main(mode, models, seed, dmax, out, dmin=3):
    rng = np.random.default_rng(int(seed))
    tally = {"models": 0, "with invariants": 0, "vacua": 0, "plain": 0, "unitary": 0, "complex": 0, "none": 0,
             "outside, unitary": 0, "outside, complex": 0, "outside, none": 0, "not polished": 0}
    bad, t0 = [], time.time()
    for k in range(int(models)):
        r = one(rng, mode, int(dmax), int(dmin))
        tally["models"] += 1
        if r is None:
            continue
        tally["with invariants"] += 1
        for x in r["found"]:
            tally["vacua"] += 1
            if isinstance(x, dict):
                bad.append(x | {"model": k})
                tally[x["verdict"]] += 1
            else:
                tally[x] += 1
        if k % 5 == 4:
            print(k + 1, tally, f"{time.time() - t0:.0f} s", flush=True)
    print("RESULT", mode, tally)
    json.dump({"mode": mode, "seed": int(seed), "dmax": int(dmax), "dmin": int(dmin), "tally": tally, "kept": bad}, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
