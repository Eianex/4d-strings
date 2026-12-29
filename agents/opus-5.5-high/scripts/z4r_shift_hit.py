# ruff: noqa: E501, E741
r"""Cheap tests of the strings with the clean symmetry (matter 1/4, Higgs 0, W 1/2)  (task z4r-shift, step 4)

For every symmetry element of a hit: classes of all fields (quarter turns), exact cubic Yukawa couplings of the protected H_u and H_d, neutral fields of class 0 that may be switched on, D = 0 with them (all Cartan charges,
Fayet-Iliopoulos term included), U(1)s and hidden groups left, extra pairs with a cubic mass, right-handed neutrinos of class 1/4 with a cubic Majorana mass.
Run: python FILE CLASSES.json EXE OUT.json turn|pure [rows ...]
"""
import json
import subprocess
import sys
from collections import Counter

import numpy as np
import target_symmetry_flip as ts
import z4r_shift_classes as zs
from scipy.optimize import linprog
from z4r_build_classes import Rows

zp = zs.zp


def elements(h, exe, target, cap=4096):
    """Classes of all rows for every element that gives the target (basis of target_symmetry_flip.count): array elements x rows, mod 4."""
    lift = h.torus()
    kinds = sorted(h.S.items(), key=lambda t: len(t[1][0]) + len(t[1][1]) + (t[0] not in target))
    Y, n, red, F, depth = (h.X @ lift.T) % 4, len(lift), [], [], []

    def new(v):
        v = v.copy()
        for p, w in red:
            if v[p]:
                v ^= w
        nz = np.flatnonzero(v)
        if len(nz):
            red.append((nz[0], v))
        return bool(len(nz))
    for _, (I, J) in kinds:
        F += [Y[r] % 2 for r in [*I, *J] if new(Y[r] % 2)]
        depth.append(len(F))
    F += [e for e in np.eye(n, dtype=int) if new(e)]
    Y = (Y @ ts.inverse2(np.array(F))) % 4
    txt = [f"{n} {len(kinds)}"]
    for (k, (I, J)), B in zip(kinds, depth, strict=True):
        txt.append(" ".join(map(str, target.get(k, (0, 0, 0, 0)))) + f" {B} {len(I)} {len(J)}")
        txt += [f"{h.b4[r] % 4} {int(h.par[r])} " + " ".join(map(str, Y[r])) for r in [*I, *J]]
    out = subprocess.run([exe, str(cap)], input="\n".join(txt), capture_output=True, text=True, check=True).stdout.split()
    z = np.array(out, np.int64).reshape(-1, 2)
    b = (z[:, :1] >> np.arange(n) & 1) + 2 * (z[:, 1:] >> np.arange(n) & 1)
    return (b @ Y.T + h.b4) % 4


def by_field(h, v, n):
    """[set of classes of the field in quarter turns]: exchanged pairs give their two combinations (halves if odd)."""
    c = [None] * n
    for (i, j, *_), x in zip(h.rows, v, strict=True):
        if j < 0:
            c[i] = (float(x),)
        else:
            c[i] = c[j] = (x / 2, x / 2 + 2)
    return c


def dflat(q, t):
    """q: charges of the fields that may be on (rows), t: trace.  Largest support with sum x q = -t, x >= 0 (one LP for each field not yet reached)."""
    on = np.zeros(len(q), bool)
    base = linprog(np.zeros(len(q)), A_eq=q.T, b_eq=-t, method="highs")
    if base.status:
        return None
    on |= base.x > 1e-7
    for i in range(len(q)):
        if not on[i]:
            c = np.zeros(len(q))
            c[i] = -1
            r = linprog(c, A_eq=q.T, b_eq=-t, bounds=(0, 1e4), method="highs")
            if r.status == 0:
                on |= r.x > 1e-7
    return on


def study(r, exe, most=400):
    lat, h, s = zp.lats()[r["case"]], np.array(r["h"]) / 144, np.array(r["s432"]) / 432
    fl = zs.load(lat, h, s, r["kappa"], r["c"], r["w"], r["Y"])
    acts = zs.unique(zp.actions(fl, r["case"], h, want=zs.HALF, s=s)[0])
    import z4r_rest_action as ra
    from a2cubed_28_z4r_symmetry import setup
    from z4r_e16b_phases import export
    keep = {}

    def spy(amp, *a, **k):
        keep["amp"] = amp
        return old(amp, *a, **k)
    old, ra.checks = ra.checks, spy
    zp.actions(fl, r["case"], h, want=zs.HALF, s=s)
    ra.checks = old
    del setup, export
    c3 = {}
    for t in zs.ru.cubic(fl):
        try:
            z = complex(keep["amp"].cubic(t))
        except AssertionError:
            continue
        if abs(z) > 1e-6:
            c3[tuple(sorted(t))] = abs(z)
    E = lat.euclid
    q = E(np.array([f.charge for f in fl.f], float) / 432)
    alg = fl.alg
    lab = [f.lab for f in fl.f]
    Q = [i for i, l in enumerate(lab) if l == (0, 1, 1, 1)]
    neutral = [i for i, l in enumerate(lab) if l == (0, 0, 0, 0)]
    hid = [k for k in range(len(alg)) if k not in (r["c"], r["w"])]
    charged = {i: [alg[k][0] for k in hid if np.abs(q[i] @ alg[k][2].T).max() > 1e-6] for i in neutral}
    _, d, vt = np.linalg.svd(E(lat.I), full_matrices=False)
    B = vt[d > 1e-9]
    out = []
    for a in acts:
        H = Rows(fl, a)
        if H.note:
            continue
        H.S.pop(("2", 0.), None)
        el = elements(H, exe, ts.TARGET)
        tried, seen = 0, set()
        for v in el[np.random.default_rng(1).permutation(len(el))[:most]]:
            c = by_field(H, v, len(fl.f))
            tried += 1
            has = lambda i, x: any(abs((y - x + 2) % 4 - 2) < 1e-9 for y in c[i])   # noqa: E731, B023
            low = lambda y6, x: [i for i, l in enumerate(lab) if l[:2] == (0, 0) and l[2] == -1 and l[3] == y6 and has(i, x)]   # noqa: E731, B023
            hu, hd = low(3, 0), low(-3, 0)
            up = {t: z for t, z in c3.items() if sum(lab[i][:2] == (0, 1) and lab[i][2:] == (1, 1) for i in t) == 1 and any(lab[i][3] == -4 for i in t) and any(i in hu for i in t)}
            down = {t: z for t, z in c3.items() if any(lab[i][3] == 2 and lab[i][2] == 0 for i in t) and any(i in hd for i in t)}
            on = [i for i in neutral if has(i, 0)]
            res = {"half turn": a["kind"], "H_u of class 0": len(hu), "H_d of class 0": len(hd), "up couplings, cubic": sorted(round(z, 3) for z in up.values()), "up couplings with any doublet, classes of the doublet": sorted({str(c[i]) for t in c3 if sum(lab[j] == (0, 1, 1, 1) for j in t) == 1 and any(lab[j][3] == -4 for j in t) for i in t if lab[i] == (0, 0, -1, 3)}), "Q in them": sorted({i for t in up for i in t if lab[i][3] == 1}), "down couplings, cubic": len(down),
                   "neutral fields of class 0": len(on), "of them hidden singlets": sum(not charged[i] for i in on)}
            tr = q.sum(0) @ B.T
            for nm, ids in (("hidden singlets", [i for i in on if not charged[i]]), ("all", on)):
                if not ids:
                    res[nm] = "nothing to switch on"
                    continue
                f = dflat(q[ids] @ B.T, tr)
                if f is None:
                    res[nm] = "no D = 0"
                    continue
                ids = [i for i, z in zip(ids, f, strict=True) if z]
                rk = np.linalg.matrix_rank(q[ids], 1e-6) if ids else 0
                left = [alg[k][0] + f"_{alg[k][1]}" for k in hid if not any(alg[k][0] in charged[i] and np.abs(q[i] @ alg[k][2].T).max() > 1e-6 for i in ids)]
                rank_left = sum(int(x.split("_")[0][1:]) for x in left)
                res[nm] = {"on": len(ids), "hidden groups whole": left, "extra U(1) or rank left": int(len(B) - 4 - rk - rank_left)}
                S = set(ids)
                heavy = {tuple(sorted(i for i in t if i not in S)) for t in c3 if sum(i in S for i in t) == 1}
                res[nm]["pairs with a cubic mass"] = dict(Counter(str(tuple(abs(x) if isinstance(x, (int, float)) else x for x in lab[p[0]])) for p in heavy if len(p) == 2 and any(lab[p[0]])))
                nu = [i for i in neutral if has(i, 1)]
                res[nm]["neutrinos of class 1/4 with cubic Majorana mass, of"] = [len({i for p in heavy for i in p if i in nu and all(j in nu for j in p)}), len(nu)]
            k = json.dumps(res, sort_keys=True)
            if k not in seen:
                seen.add(k)
                out.append(res)
        if len(el):
            print("  ", a["kind"], "elements", len(el), "looked at", tried, "different outcomes", len([x for x in out if x["half turn"] == a["kind"]]), flush=True)
    del Q
    return out


def main(src, exe, path, kind, *which):
    zs.turn(kind)
    zs.co.vectors = zs.vectors
    res = []
    for r in json.load(open(src))["rows"]:
        if not any(t.get("good") for t in r.get("tests") or []) or (which and str(r["row"]) not in which):
            continue
        print(r["row"], r["parent"], r["algebra"], "k_Y", r["kY"], r.get("extra pairs [Q, u, d, H, e], others"), r.get("forces"), flush=True)
        o = study(r, exe)
        for x in sorted(o, key=lambda x: (-len(x["up couplings, cubic"]), str(x)))[:4]:
            print("      ", x, flush=True)
        res.append({k: r[k] for k in ("row", "parent", "case", "h", "s432", "kappa", "algebra", "kY", "Y", "c", "w")} | {"outcomes": o})
        json.dump(res, open(path, "w"), default=str)


if __name__ == "__main__":
    main(*sys.argv[1:])
