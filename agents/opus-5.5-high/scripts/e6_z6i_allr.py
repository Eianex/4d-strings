"""Steepest free neutral direction with fields of any r (k = 0): exact D-term part + smooth part
(task z6i-stability). Smooth part: computed (K files of e6_z6i_quick) or, if missing, the estimate
of e6_z6i_filter from the count of massless states. A copy of a charge takes the lowest computed
value; a cubic term between any copies of two charges forbids using both.
The slope is given with the masses, with every mass raised by its error (0.6 computed, RMS
estimated), and for the fields of one r. D_i from pole{ROW}.pkl or the supertrace over the massless
states.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ROW ... | scan OUT     (ROW = Y103)
"""

import json
import pickle
import sys
import time
from pathlib import Path

import e6_z6i_filter as fi
import e6_z6i_free as fr
import e6_z6i_massless as ml
import e6_z6i_quick as qu
import e6_z6i_rank as rk
import e6_z6i_su4 as su
import numpy as np


def computed(row):
    out = []
    for a in range(4):
        f = qu.TMP / f"K{row}_{a}.0.json"
        d = json.loads(f.read_text()) if f.exists() else {"values": {}}
        if len(d["values"]) == 4 and d["fields"]:
            m = qu.W4 @ np.array([d["values"][str(i)] for i in qu.NODES])
            for o, t in zip(d["fields"], m, strict=True):
                x, r = np.array(o["x"]), np.array(o["r"])
                out += [(x, r, t), (-x, -r, t)]
    return out


def supertrace(c):
    """D_i = - sum over the massless states of (-1)^F q r_i, i = 1, 2, 3: the exact massless part of
    the one-loop D-terms. The rest is at most 0.4 on row 3 (values up to 24)."""
    s = c.s
    return -np.array([(c.sign[:, None] * s["q"] * s["r"][:, [i]]).sum(0) for i in (1, 2, 3)])


def main(row, short=False):
    """`short`: only fields of any r; returns for each frame [neutral charges, cubic terms, charges
    in no cubic term, slope, slope with every error against it, the same two for the charges in no
    cubic term, [[(weight, sector, total, smooth, error, charge, r)] of each]]."""
    res = []
    c = ml.Count(su.row_of(row))
    m, full = c.m, c.s
    pole = qu.TMP / f"pole{row}.pkl"
    D = supertrace(c)
    if pole.exists():
        d = np.array(pickle.loads(pole.read_bytes())["D"][1:])
        print(row, "D_i, largest difference with the supertrace", abs(d - D).max().round(2))
        D = d
    roots, s, known = rk.roots_of(m), fr.chiral(m), set()
    comp = computed(row)
    n = len(s["q"])
    mult = fr.multiplets(np.vstack([s["q"], *[x[None] for x, _, _ in comp]]), roots)

    def mass(i):
        t = [z for j, (_, r, z) in enumerate(comp) if mult[n + j] == mult[i]
             and np.abs(r - s["r"][i]).max() < 1e-3]
        pole = -s["r"][i][1:] @ D @ s["q"][i]
        if t:
            return pole + min(t), min(t), .6
        a = min(s["a"][i], 6 - s["a"][i])
        j = np.flatnonzero((c.r0 == 0) & (full["a"] == s["a"][i]) & (full["k"] == 0) & (
            np.abs(full["q"] - s["q"][i]).max(1) < 1e-4) & (
            np.abs(full["r"] - s["r"][i]).max(1) < 1e-3))
        x = np.mean([c(y) for y in j]) + 2 * s["q"][i] @ s["q"][i] - 1.36
        x = fi.FIT[a][0] * x + fi.FIT[a][1]
        return pole + x, x, fi.RMS[a]

    for k, ((a, b, w, f), _) in enumerate(rk.frames(m, roots)):
        y = f - (4 * a + 2 * b) / 3 - w
        sel = np.flatnonzero(np.abs(s["q"] @ np.stack([a, b, w, y], 1)).max(1) < 1e-4)
        if tuple(sel) in known:
            continue
        known.add(tuple(sel))
        lab = np.hstack([s["q"][sel], s["r"][sel], s["a"][sel, None]])
        _, u, inv = np.unique(np.round(lab, 3), axis=0, return_index=True, return_inverse=True)
        inv = inv.ravel()
        cub = {tuple(sorted(int(inv[i]) for i in t)) for t in fr.cubics(s, sel)}
        on = sel[u]
        v = np.array([mass(i) for i in on])
        rs = np.round(s["r"][on], 3)
        got, pick = [], []
        out = np.flatnonzero(~np.isin(np.arange(len(on)), [x for t in cub for x in t]))
        sets = [("all", np.arange(len(on))), ("in no cubic term", out)]
        if not short:
            sets += [(str(r.tolist()), np.flatnonzero(np.abs(rs - r).max(1) < 2e-3))
                     for r in np.unique(rs, axis=0)]
        for name, i in sets:
            back = {int(x): y for y, x in enumerate(i)}
            cb = {tuple(back[t] for t in e) for e in cub if all(t in back for t in e)}
            for up in (0, 1):
                z = v[i, 0] + up * v[i, 2]
                x = fr.ray(s["q"][on[i]], mult[on[i]], cb, cost=z)[0] if len(i) else None
                if x is None:
                    got.append(None)
                    if not up and not short:
                        print(row, "frame", k, name, "none")
                    continue
                j = np.flatnonzero(x)
                got += [round(float(x @ z), 2)]
                if short:
                    pick.append([(round(float(x[t]), 4), int(s["a"][on[i[t]]]),
                                  *np.round(v[i[t]], 2).tolist(),
                                  s["q"][on[i[t]]].round(6).tolist(), rs[i[t]].tolist())
                                 for t in j])
                    continue
                print(row, "frame", k, name, "neutral", len(i), "cubics", len(cb),
                      "errors against" if up else "", "slope", round(float(x @ z), 2),
                      [(int(s["a"][on[i[t]]]), round(float(x[t]), 3),
                        *np.round(v[i[t]], 1).tolist()) for t in j], flush=True)
        if short:
            res.append([len(on), len(cub), len(out), *got, pick])
    return res


def scan(out):
    """Every spectrum, those that pass the Yukawa table first."""
    models = json.loads(fr.DATA.read_text())["models"]
    out = Path(out)
    res, t = json.loads(out.read_text()) if out.exists() else {}, time.time()
    good = [i for i, m in enumerate(models) if any(x["pass"] for x in m["readings"])]
    for i in good + [i for i in range(len(models)) if i not in good]:
        if str(i) not in res:
            res[str(i)] = main(f"Y{i}", True)
            print(i, "PASS" if i in good else "", round(time.time() - t), "s",
                  *[x[:-1] for x in res[str(i)]], flush=True)
            out.write_text(json.dumps(res))


if __name__ == "__main__":
    if sys.argv[1] == "scan":
        scan(sys.argv[2])
    else:
        for name in sys.argv[1:]:
            main(name)
