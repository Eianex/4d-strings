# ruff: noqa: E501
"""551D40AD725A, character 39 (task 551d-rsym), the third kind of support: a support with F = 0 proved at all orders plus ONE more field phi with a small vev. For each phi: the least degree of a
term of W with at most one field off on the enlarged support (table to degree 10 with all rules; beyond it G, S, H, P with exponents <= 40), how many powers of phi it has, and the pair ranks.
Run: python FILE X.pkl SUPPORTS.json OUT.json FIRST LAST
"""

import json
import sys

import numpy as np
import rsym_551d as rs
import rsym_551d_tree as tr
import structure_551d as st

if __name__ == "__main__":
    path, sup, out, a, b = sys.argv[1:]
    lb = rs.Labels(path)
    ms, x = st.Masses(lb.d), lb.x.astype(int)
    want = {nm: min(len(r), len(c)) - (nm == "Higgs") for nm, (t, r, c) in ms.bl.items()}
    res = []
    for z in json.load(open(sup))["found"][int(a): int(b) + 1]:
        on0, rows = lb.mask(z["on"]), []
        for i in np.flatnonzero(~on0):
            on = on0.copy()
            on[i] = True
            viol = [x[k] for k in np.flatnonzero(x[:, ~on].sum(1) <= 1)]
            if not viol:
                piv = lb.lattice(on)
                for j in ([None] if rs.inside(piv, lb.w) else []) + [int(j) for j in np.flatnonzero(~on) if rs.inside(piv, lb.wl[j])]:
                    e = tr.beyond(lb.ru, [] if j is None else [lb.ids[j]], on, 11 - (j is not None))
                    if e is not None:
                        if j is not None:
                            e[j] += 1
                        viol.append(e)
            best = min(viol, key=lambda e: (e.sum(), -e[i])) if viol else None
            rk = {nm: ms.bound(nm, on, 8) for nm in ms.bl}
            rows.append({"phi": lb.keys[i], "least degree of a violation": None if best is None else int(best.sum()), "that term": None if best is None else st.mono(lb.keys, best),
                         "powers of phi": None if best is None else int(best[i]), "pairs short": int(sum(max(0, want[nm] - rk[nm]) for nm in want))})
        rows.sort(key=lambda r: -(r["least degree of a violation"] or 99))
        res.append({"support": z["name"], "rows": rows})
        print(z["name"], [(r["phi"], r["least degree of a violation"], r["powers of phi"], r["pairs short"]) for r in rows], flush=True)
        json.dump(res, open(out, "w"), indent=1)
