# ruff: noqa: E501
"""Anomalous vector of the stored models, read from the exact chiral index (task exact-point).

T = sum over left-handed massless fermions of their charge vector. The one-loop Fayet-Iliopoulos term is proportional
to T, so T = 0 is the condition for the exactly solvable point to be a vacuum with every field at zero. No draws.

a2     lattices of right part A2^3, Z6-I x Z3: the stored lists (78, wide, wide2, wide2_b, wide2_c)
det    the 284 entries of det 192 (index_audit.json), Z6-I, all 22 charges
flat   D-flat directions of the T = 0 models of the first list, every field counted, positivity by linear programs
others Z2 x Z6-II (18 contents), Z3 x Z6-I (16 shifts, three torsions, three lifts), dot's lattices
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE a2|det|flat|others OUT.json
"""

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"


def simple_type(r, ip):
    """Sorted (rank, number of roots, norm of the longest) of the simple factors of a root set, and its rank."""
    if not len(r):
        return [], 0
    g = np.abs(ip(r, r)) > 1e-6
    left, out = set(range(len(r))), []
    while left:
        c = {left.pop()}
        todo = list(c)
        while todo:
            i = todo.pop()
            new = {j for j in left if g[i, j]}
            left -= new
            c |= new
            todo += new
        c = sorted(c)
        x = r[c]
        out.append((int(np.linalg.matrix_rank(x, tol=1e-6)), len(c), round(float(np.diag(ip(x, x)).max()), 3)))
    return sorted(out), int(np.linalg.matrix_rank(r, tol=1e-6))


def a2(out):
    import a2cubed_index as ix
    import a2cubed_lattices as al

    base = list(al.cases().values())
    res = []
    for f in ("a2cubed_definitions", "a2cubed_wide", "wide2", "wide2_b", "wide2_c"):
        d = json.loads((DATA / f"{f}.json").read_text())
        for i, m in enumerate(d["models"]):
            lat = base[int(m["case"])]
            h, s = np.array(m["432 h"], float) / 432, np.array(m["432 s"], float) / 432
            row = {"list": f, "i": i, "key": m.get("key"), "case": int(m["case"]), "n": lat.n, "det I": int(lat.detI), "rank I": int(lat.r)}
            kaps = [m["kappa"]] if "kappa" in m else [0, 1, 2]
            row["T2"], row["net fermions"] = [], []
            for k in kaps:
                x = ix.Index(lat, h, s, k)
                q, n = x.net()
                t = n @ q
                row["T2"].append(round(float(lat.ip(t, t)), 6))
                row["net fermions"].append(round(float(np.abs(n).sum())))
                assert ix.gs(lat, q, n) < 1e-9
            r = x.roots()
            row["group"], row["semisimple rank"] = simple_type(r, lat.ip)
            res.append(row)
        print(f, len(d["models"]), Counter(min(x["T2"]) < 1e-9 for x in res if x["list"] == f), flush=True)
        Path(out).write_text(json.dumps(res))


def det(out):
    import index_audit_rank22 as ir

    rows = json.loads((DATA / "index_audit.json").read_text())["three families at (2, 2, 10/3)"]
    res, lift = [], (None, None)
    for i, m in sorted(enumerate(rows), key=lambda z: int(z[1]["lattice"])):
        t = int(m["lattice"])
        if lift[0] != t:
            lift = t, ir.Lift(t)
        x = lift[1]
        sp, roots = x.spectrum(np.array(m["216 h"], float) / 216)
        q, n = ir.net(sp, x.keys)
        t22 = n @ q
        group, ss = simple_type(roots, lambda a, b: a @ ir.metric(b).T)
        res.append({"entry": i, "model": f"{t}:{m['class']}", "T2": round(float(t22 @ ir.metric(t22)), 6),
                    "T2 by sector": {k: round(float((b @ a) @ ir.metric(b @ a)), 4) for k, (a, b) in sp.items() if len(a)},
                    "fermions": int(sum(b.sum() for _, b in sp.values())), "neutral": int(sum(b[np.abs(a).max(1) < 1e-6].sum() for a, b in sp.values() if len(a))),
                    "group": group, "abelian rank": 22 - ss, "pairs": m["pairs before breaking"]})
        Path(out).write_text(json.dumps(res))
    print(len(res), "T = 0:", [r["model"] for r in res if r["T2"] < 1e-6])
    print(Counter(r["abelian rank"] for r in res), Counter(r["neutral"] for r in res), Counter(r["T2"] for r in res).most_common(8))


def on_set(q):
    """Rows of q that can all be on together with sum x q = 0, x >= 0 (T = 0: the Cartan part of D = 0)."""
    from scipy.optimize import linprog

    on = np.abs(q).max(1) < 1e-9
    todo = np.ones(len(q), bool)
    while todo.any() and not on.all():
        # maximise sum y with 0 <= y <= 1, y <= x: every row that can be on is found at once
        n = len(q)
        r = linprog(np.r_[np.zeros(n), -np.ones(n)], A_eq=np.hstack([q.T, np.zeros((q.shape[1], n))]), b_eq=np.zeros(q.shape[1]),
                    A_ub=np.hstack([-np.eye(n), np.eye(n)]), b_ub=np.zeros(n), bounds=[(0, None)] * n + [(0, 1)] * n, method="highs-ds")
        assert r.status == 0
        on |= r.x[n:] > 0.5
        break
    return on


def count_flat(q, n, roots, frame, ip):
    """q: charges with multiplicities n (left-handed chiral), frame = (a, b, w, y) with y the hypercharge vector."""
    fr = np.array(frame)
    z = np.abs(ip(q, fr)).max(1) < 1e-6
    a, b, w, _ = fr
    real = n.astype(float).copy()
    for i in np.flatnonzero(z):                                  # weight zero of octets and triplets
        for r in (a, b, w):
            real[i] -= n[np.abs(q - q[i] - r).max(1) < 1e-6].sum()
    z &= real > 0
    qs, ns = q[z], real[z]
    on = on_set(qs)
    rk = len(ip(fr, fr)) * 0 + int(np.linalg.matrix_rank(np.vstack([roots, q]), tol=1e-6))
    neutral = np.abs(ip(roots, fr)).max(1) < 1e-6 if len(roots) else np.zeros(0, bool)
    span = int(np.linalg.matrix_rank(qs[on], tol=1e-6)) if on.any() else 0
    kept = np.abs(ip(roots, qs[on])).max(1, initial=0) < 1e-6
    dim_c = rk - 3 + int(neutral.sum())                          # generators that commute with SU(3) x SU(2)
    stab = rk - span - 3 + int((neutral & kept).sum())
    return {"rank": rk, "SM singlets": int(ns.sum()), "zero charge": int(ns[np.abs(qs).max(1) < 1e-9].sum()), "can be on": int(ns[on].sum()),
            "commutant": dim_c, "left of the commutant (Y included)": stab, "roots left": int(kept.sum()),
            "D-flat complex dimension": int(ns[on].sum()) - dim_c + stab}


def flat(out):
    import a2cubed_check_engine as ce
    import a2cubed_check_models as cm
    import a2cubed_lattices as al
    import a2cubed_wide_filters as wf
    from a2cubed_check_left import Left

    d = json.loads((DATA / "a2cubed_wide.json").read_text())["models"]
    res = []
    for m in d:
        if m["key"] not in ("EE876EACA315", "AFC8B5BBFA11", "04A4BC50408C", "0BD94F2B2C3F", "8B43F05E4615", "551D40AD725A", "0D0A9B9832EE", "B565D9970A05", "C14C91A0588D"):
            continue
        base = list(al.cases().values())[int(m["case"])]
        lat = Left(base.kinds, base.code.tolist(), base.perm, base.sign)
        st = wf.Study(lat, {"h": m["432 h"], "s": m["432 s"], "frame": m["432 frame a, b, w, F"]}, *m["engine (order of planes, torsion)"], cm.glue_vectors(lat))
        sp = st.sp
        q = np.array(list(sp.chiral), float) / ce.U
        n = np.array(list(sp.chiral.values()))
        a, b, w, f = st.fr
        y = f - (4 * a + 2 * b) / 3 - w
        roots = cm.factors(sp)[1]
        r = {"key": m["key"], "chiral": int(n.sum()), "T": float(np.abs(n @ q).max()), **count_flat(q, n, roots, (a, b, w, y), lat.ip)}
        r["extra pairs"] = m["extra pairs (l1, l2, 2T, 6Y)"]
        res.append(r)
        print(r, flush=True)
        Path(out).write_text(json.dumps(res))


def others(out):
    import z3xz6_index as zx
    import z6ii_check_engine as ze

    res = {"Z2 x Z6-II": {}, "Z3 x Z6-I": {}, "dot": {}}
    shifts = ze.right_shift()
    for f in ("z6ii_check_definitions", "z6ii_rest_definitions"):
        d = json.loads((DATA / f"{f}.json").read_text())
        for rec in d["models"]:
            m = ze.Model(rec, d["form"], shifts, int(rec["torsion k"]))
            ze.analyse(m)
            z = [k for k in m.chi if not any(k)]
            res["Z2 x Z6-II"][f"{f} {rec['content']}"] = {"group": rec["group"], "|T|": round(ze.green_schwarz(m, m.chi)[2], 5),
                                                           "neutral chiral": int(sum(m.chi[k] for k in z)), "fermions": int(sum(m.chi.values()))}
            Path(out).write_text(json.dumps(res))
    x = json.loads((DATA / "z3xz6_siblings.json").read_text())["h, s"]
    for name, r in x.items():
        h, s = np.array(r["216 h"]) / 216, np.array(r["216 s"]) / 216
        res["Z3 x Z6-I"][name] = []
        for lift in (0, 1, 2):
            for kappa in (0, 1, 2):
                try:
                    m = zx.Model(r["case"], h + lift * lift_vector(r["case"]), s, kappa, None)
                    q, n = m.net()
                    res["Z3 x Z6-I"][name].append(round(float(np.linalg.norm(n @ q)), 4))
                except AssertionError:
                    res["Z3 x Z6-I"][name].append("not consistent")
        Path(out).write_text(json.dumps(res))
    import e6_dot_lattices as dl
    import e6_dot_n1_spectrum as sp
    for name in json.loads((dl.DATA.parent / "e6_dot_three_models.json").read_text()):
        if name.endswith(" susy"):
            _, co, y, v, q, n, _, lev, _ = sp.load(name)
            ro = [v[np.argmax(v @ c / np.linalg.norm(c) / np.linalg.norm(v, axis=1))] for c in co]
            t = n @ q
            res["dot"][name] = {"levels": lev, "T2": round(float(t @ t), 4), **count_flat(q, n, v, (*ro, y), lambda a, b: a @ b.T)}
    Path(out).write_text(json.dumps(res))
    print(json.dumps(res))


def lift_vector(case):
    """The vector w of the other lifts of phi (z3xz6_sib_index.py)."""
    import z3xz6_index as zx

    return zx.class_vector(case).reshape(-1)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
