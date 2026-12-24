"""Last checks of task z3xz6-search on chosen models.
`second MODELS.jsonl NAME...`  all left-handed charged fields, charge by charge: index of
          z3xz6_index.py against z3xz6_check_spectrum.py.
`yukawas MODELS.jsonl NAME K`  lowest orders of the up, down and lepton Yukawas and of u d d, Q Q
Q L,
          u u d e inside each matter parity (light fields: any copy with the right phase is
          counted).
`open CLASSES.npz CASE CLASS LIFT KAPPA NODES`  one hypercharge search with more nodes.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE MODE ...
"""

import json
import sys
import time

import numpy as np
import z3xz6_groups as gr
import z3xz6_index as zx
import z3xz6_inside as ins
import z3xz6_rank as rk
import z3xz6_search_y as sy
import z3xz6_sib_hyper as hy
import z3xz6_sib_index as si
import z3xz6_sib_spectra as sp
import z3xz6_vacua as vc


def read(path):
    return {r["name"]: r for r in map(json.loads, open(path, encoding="utf8"))}


def second(path, *names):
    rows = read(path)
    for n in names:
        r = rows[n]
        a = si.mine(sp.record(sp.model(r, r["torsion"], r["lift"])))
        w = zx.class_vector(r["case"]).ravel()
        res = {}
        for lift in (0, 1, -1):
            for kappa in range(3):
                b = si.lattice_count(r, lift * w, kappa)
                c = {tuple(-x + 0.0 for x in k): v for k, v in b.items()}
                res[lift, kappa] = min(si.distance(a, b), si.distance(a, type(b)(c)))
        best = min(res, key=res.get)
        print(
            n,
            "fields",
            sum(a.values()),
            "difference",
            res[best],
            "at (lift, kappa)",
            best,
            "| other variants at least",
            min(v for k, v in res.items() if k != best),
            flush=True,
        )


def yukawas(path, name, kmax=4):
    m, kmax, t0 = rk.load(read(path)[name]), int(kmax), time.time()
    for c in rk.characters(m, vc.Monomials(m, 1)):
        if c["udd"] or c["QLd"] or c["LLe"]:
            continue
        mo = vc.Monomials(m, (kmax + 1) // 2, [int(m.s[i]) for i in c["even"]])
        out = {}
        for op, x in ins.operators(m).items():
            a = ins.orders(mo, x, kmax)
            out[op] = {int(k): int((a == k).sum()) for k in np.unique(a)}
            if op in ("up", "down"):
                out[op + ", rank by order for each doublet"] = {
                    h: ins.growth(a[:, :, h], kmax)
                    for h in range(a.shape[2])
                    if (a[:, :, h] >= 0).any()
                }
        print(
            name, len(c["even"]), "even;", json.dumps(out), round(time.time() - t0), "s", flush=True
        )


def reopen(path, case, i, lift, kappa, nodes):
    d, i, lift = np.load(path), int(i), int(lift)
    h, s = gr.shifts(d["rows"][i], d["basis"])
    h = h + (0, 1, -1)[lift] * zx.class_vector(case).ravel()
    m, t0 = zx.Model(case, h, s, int(kappa)), time.time()
    v = sy.clean(m.vectors()[0], case)[0]
    x = sy.Spec(*sy.fields(m), v)
    for k, co in x.frames():
        if x.level(k[0], "A2") == x.level(k[1], "A1") == 2 and sy.colour(m.net(), co):
            e = hy.orient(x.entries(co))
            if e:
                z = hy.Search(e, x.trace, int(nodes))
                print(
                    case,
                    i,
                    lift,
                    kappa,
                    k,
                    "complete",
                    z.full,
                    "nodes",
                    z.nodes,
                    "k_Y",
                    sorted(round(2 * y @ y, 4) for y, _ in z.found),
                    round(time.time() - t0),
                    "s",
                    flush=True,
                )


if __name__ == "__main__":
    {"second": second, "yukawas": yukawas, "open": reopen}[sys.argv[1]](*sys.argv[2:])
