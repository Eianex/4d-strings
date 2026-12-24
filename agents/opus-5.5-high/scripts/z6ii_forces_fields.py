# ruff: noqa: E501
r"""Field list of a Z2 x Z6-II content for the vacuum search, in integers (task z6ii-forces).

Engine and states: z6ii_check_engine.py and z6ii_check_top.py (branch local-z6ii-check), no code of z6ii-rest. One row for each component of each
left-handed field: 14 charges, x parity a, power b of eta, right momentum (12 P, 6 r), Standard Model weights, and the hidden multiplet:
components that share (b, P, r) and the charges orthogonal to the hidden roots. x-twisted vectors carry hidden roots, so the components of one
multiplet can lie in both x sectors; `label` of z6ii_check_flat.py separates them and is not used.
Also: gauge roots, metric of the charges, shift V of eta, and the allowed cubic Q u^c H_u.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE CONTENT OUT.json DEFINITIONS.json
"""

import json
import sys
from pathlib import Path

import numpy as np
import z6ii_check_engine as ze
import z6ii_check_top as top


def main(content, out, defs):
    ze.DATA = Path(defs)
    m = top.load(int(content))
    st = top.states(m)
    roots = [q for q in m.vec if any(q)]
    hid = [q for q in roots if not np.any(m.weights([q]))]
    r = np.array(hid, float)
    g = r @ m.gfi @ r.T
    proj = np.eye(14) - m.gfi @ r.T @ np.linalg.pinv(g, rcond=1e-9) @ r        # q -> part orthogonal to the hidden roots
    ids, rows = {}, []
    for s in st:
        key = s["b"], tuple(np.round(12 * s["P"]).astype(int).tolist()), tuple(s["r"].tolist()), tuple(np.round(s["q"] @ proj, 3).tolist()), s["w"]
        rows.append({"q": s["q"].tolist(), "a": s["a"], "b": s["b"], "P12": list(key[1]), "r6": list(key[2]), "w": list(s["w"]),
                     "multiplet": ids.setdefault(key, len(ids)), "osc": s["osc"], "copy": s["copy"], "p": np.round(s["p"], 6).tolist()})
    at = {id(s): i for i, s in enumerate(st)}
    c, qs, us, hs, neutral = top.couplings(m)
    st2 = top.states(m)                                              # couplings() builds its own list, same order
    pos = {}
    for i, s in enumerate(st2):
        pos.setdefault(s["w"], []).append(i)
    cub = [[pos[0, 1, 1, 1][i], pos[0, -1, 0, -4][j], pos[0, 0, -1, 3][k]] for i, j, k in c]
    assert len(at) == len(st) and all(tuple(rows[i]["w"]) == s["w"] and rows[i]["q"] == s["q"].tolist() for i, s in enumerate(st2))
    alg = [{"rank": a[0], "level": 2 if a[2] == [1.] else 1, "hidden": set(a[3]) <= set(hid), "roots": [list(x) for x in a[3]]} for a in ze.algebra(m)]
    weak = next(q for q in roots if tuple((m.sign * m.weights([q])[0]).tolist()) == (0, 0, 2, 0))
    res = {"content": int(content), "fields": rows, "hidden roots": [list(q) for q in hid], "algebra": alg, "weak root": list(weak),
           "metric x 1296": (m.gfi / 1296).tolist(), "V": m.v.tolist(), "cubic up (Q, u, H)": cub, "neutral triples": neutral}
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo)
        fo.write("\n")
    print(len(rows), "components", len(ids), "multiplets; hidden", [(a["rank"], a["level"]) for a in alg if a["hidden"]], "cubic", len(cub), "of", neutral)


if __name__ == "__main__":
    main(*sys.argv[1:])
