"""Neutral free directions and charged obstructions of a Z6-I model with the masses of
e6_z6i_quick (task z6i-stability): e6_z6i_vacuum with four points of tau and error ERR.
`cubic terms` between neutral scalars are read from charges (e6_z6i_free.cubics): a direction with
two fields joined by one of them is not used.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ROW [OUT]     (ROW = 3 or Y114)
"""

import json
import pickle
import sys
from pathlib import Path

import e6_z6i_free as fr
import e6_z6i_quick as qu
import e6_z6i_states as st
import e6_z6i_su4 as su
import e6_z6i_vacuum as va
import numpy as np

ERR = .6                                    # largest error of the four-point rule on row 3
GROUPS = [f"{a}.{k}" for a in range(4) for k in range(2)]


def report(row):
    D = np.array(pickle.loads((qu.TMP / f"pole{row}.pkl").read_bytes())["D"][1:])
    out = []
    for name in GROUPS:
        f = qu.TMP / f"K{row}_{name}.json"
        if not f.exists():
            continue
        d = json.loads(f.read_text())
        if len(d["values"]) < 4 or not d["fields"]:
            continue
        m = qu.W4 @ np.array([d["values"][str(i)] for i in qu.NODES])
        for o, t in zip(d["fields"], m, strict=True):
            x, r = np.array(o["x"]), np.array(o["r"])
            out.append({"sector": name, "x": x, "r": r, "n": o["n"], "pole": -r[1:] @ D @ x,
                        "smooth": t, "error": ERR})
    return out


def main(row, out=None):
    va.TMP, va.ms.report = qu.TMP, report
    m = st.Model(qu.integral(su.row_of(row)))
    s, res = fr.chiral(m), []
    for k in range(len(pickle.loads((qu.TMP / f"q{row}.pkl").read_bytes())["frames"])):
        fields, roots, sm = va.load(row, k)
        if k == 0:
            print("sector, dimension, copies, C2, pole, smooth, total, error, weights")
            for r in va.table(fields):
                print(*r)
        even = [f for f in fields if f["singlet"] and f["sector"][2] == "0"]
        # chiral orientation, charges of the scalars with r1 + r2 + r3 = -1
        q, r = [], []
        for f in even:
            g = -1 if f["r"][1:].sum() > 0 else 1
            q.append(g * f["x"])
            r.append(g * f["r"])
        q, r = np.array(q), np.array(r)
        sel = [np.flatnonzero((np.abs(s["q"] - x).max(1) < 1e-4) & (np.abs(s["r"] - y).max(1)
                                                                    < 1e-3)) for x, y in zip(
                                                                        q, r, strict=True)]
        assert all(len(x) for x in sel)
        flat = np.concatenate(sel)
        own = np.repeat(np.arange(len(sel)), [len(x) for x in sel])
        cub = {tuple(sorted({int(own[i]) for i in t})) for t in fr.cubics(s, flat)}
        mult = np.array([f["multiplet"] for f in even])
        mu, sm_ = (np.array([f[c] for f in even]) for c in ("mu", "smooth"))
        for name, on in [("all r", np.ones(len(q), bool))] + [
                (f"r = {np.round(x, 2).tolist()}", np.abs(r - x).max(1) < 1e-3)
                for x in np.unique(np.round(r, 5), axis=0)]:
            i = np.flatnonzero(on)
            back = {int(x): y for y, x in enumerate(i)}
            cb = {tuple(back[t] for t in c) for c in cub if all(t in back for t in c)}
            x, _ = fr.ray(q[i], mult[i], cb, cost=mu[i])
            if x is None:
                print("frame", k, name, "no free direction")
                continue
            w = np.flatnonzero(x)
            v = [[round(float(x[j]), 4), even[i[j]]["sector"], even[i[j]]["dim"],
                  round(float(mu[i[j]]), 2), round(float(sm_[i[j]]), 2)] for j in w]
            print("frame", k, name, len(cb), "cubic terms, slope", round(float(x @ mu[i]), 2), v)
            res.append([k, name, round(float(x @ mu[i]), 2), v])
        for name, f in (("charged", [f for f in fields if not f["singlet"]]),
                        ("coloured", [f for f in fields if f["colour"]])):
            v, c = va.obstruction(f)
            print("frame", k, name, "most negative neutral sum", None if v is None else round(v, 2),
                  [(a, b["sector"], b["sm"], b["dim"], round(b["mu"], 1)) for a, b in c])
        res.append([k, "table", [t[:-1] + [t[-1]] for t in va.table(fields)]])
    if out:
        Path(out).write_text(json.dumps(res))


if __name__ == "__main__":
    main(*sys.argv[1:])
