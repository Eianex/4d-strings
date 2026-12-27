# ruff: noqa: E501
"""0D0A9B9832EE: why the two programs give another miss of the forces, 8.1 (wide2_chosen_checks.forces_fit) and 3.3 to 4.2 (real_w_second_masses), on the same pairs (task goldstone-review).

One change at a time on the masses of data/real_w_second_masses.json (the old point): the running; the massive vectors with the charges of e (the second program has them, a massive
vector counts -2 chiral pairs; the first leaves them out); the floor of m_S that proton dimension 5 asks with the bound of the first program; the lowest chosen mass.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [DRAWS]
"""

import json
import sys
from pathlib import Path

import numpy as np
import s551d_checks as ck
import wide2_chosen_checks as wc
from a2cubed_28_joint import Forces

DATA = Path(__file__).parent.parent / "data"
MS = 1.12 * 1.217e18
KEY = {"T0,0,2,0": "W3", "T1,1,0,0": "octet"}


def second(pairs, chosen, vec, least=1e3, floor=False):
    """The fit of the second program: grid of m_S and x, chosen masses in half decades; floor: chosen masses not below m_S."""
    f = ck.total(ck.base_grid(2), pairs) - 2 * sum(ck.shift("e", [np.log(m)]) for m in vec) if vec else ck.total(ck.base_grid(2), pairs)
    ax = np.log(10 ** np.arange(3, 17.51, 0.5))
    ok = ck.FMS >= least
    best = (9e9,)
    sh = {t: np.array([ck.shift(t, [z]) for z in ax]) for t in chosen}
    for idx in np.ndindex(*[len(ax)] * len(chosen)):
        g = np.abs(f + sum(sh[t][i] for t, i in zip(chosen, idx, strict=True))).max(2)
        mask = np.broadcast_to(ok, g.shape).copy()
        if floor:
            mask &= np.log(ck.FMS) <= min(ax[list(idx)], default=99) + 1e-9
        if not mask.any():
            continue
        g = np.where(mask, g, 9e9)
        k = np.unravel_index(np.argmin(g), g.shape)
        if g[k] < best[0]:
            best = float(g[k]), float(ck.XS[k[0]]), float(ck.FMS[k[1]])
    return [round(best[0], 2), round(best[1], 1), float(f"{best[2]:.2g}")]


def first(pairs, chosen, vec, least=1e3):
    fo = Forces()
    if vec:
        fo.f0 = fo.f0 + 2 * fo.shift("e", np.log(np.array(vec)))
    name = {"W3": "T", "octet": "8"}
    r = wc.forces_fit(fo, [(name.get(t, t), m) for t, v in pairs.items() for m in v], chosen, least)
    return [round(r[0], 2), round(r[1], 1), float(f"{r[2]:.2g}")]


def main(draws=3):
    src = json.loads((DATA / "real_w_second_masses.json").read_text())["draws"]
    new = [json.loads(z) for z in open(DATA / "m2_redo_masses.jsonl", encoding="utf8")]
    out = []
    todo = []
    for o in src[:int(draws)]:
        b = o["blocks"]
        p = {t: [z * MS for k in b if k[0] == t and k[1:].isdigit() for z in b[k]["singular values"] if z > 1e-14] for t in "QudeL"}
        p |= {"W3": [z * MS for z in o["W3"]], "octet": [z * MS for z in o["octet"]]}
        todo.append((f"old point, law {o['law'][0]} draw {o['draw']}, stored {o['forces']['no string thresholds'][0]:.2f}", p, o))
    r = new[0]
    p = {t: [float(z) * MS for k, v in r["blocks"].items() if k[0] == t and k[1:].isdigit() and k != "L1" for z in v["singular values"] if float(z) > 1e-14] for t in "QudeL"}
    p |= {KEY[k]: [float(z) * MS for z in v["singular values"]] for k, v in r["blocks"].items() if k in KEY}
    todo.append(("new point (m2-redo line 0), law A draw 0, stored 8.08", p, r))
    vec = VEC
    for name, p, _ in todo:
        p = {t: v for t, v in p.items() if v}
        ch = ["u", "d", "e"]
        row = {"point": name, "chosen": ch,
               "second program: with the vectors, m_S free": second(p, ch, vec), "the same without the vectors": second(p, ch, []), "with the vectors, m_S >= 3.1e10": second(p, ch, vec, 3.1e10), "without, m_S >= 3.1e10": second(p, ch, [], 3.1e10),
               "without, m_S >= 3.1e10, chosen masses not below m_S": second(p, ch, [], 3.1e10, True), "with the vectors, m_S free, chosen masses not below m_S": second(p, ch, vec, 1e3, True),
               "first program: without the vectors, m_S >= 3.1e10": first(p, ch, [], 3.1e10), "without, m_S free": first(p, ch, []), "with the vectors, m_S >= 3.1e10 ": first(p, ch, vec, 3.1e10), "with the vectors, m_S free": first(p, ch, vec)}
        out.append(row)
        print(json.dumps(row, indent=0), flush=True)
    (DATA / "goldstone_review_forces.json").write_text(json.dumps({"vector masses, GeV": vec, "rows": out}, indent=1) + "\n")


VEC = [6.714647505926054e17, 6.721379022412877e17]                       # the two broken roots with the charges of e, data/real_w_second_group.json

if __name__ == "__main__":
    main(*sys.argv[1:])
