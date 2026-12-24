"""Best sets of content 5 with their fields (a2cubed-rank): input for vacuum and Yukawa work.

Run: python FILE DEFINITIONS.json SETS.json OUT.json ROW:TORSION[:ORDER]
"""

import json
import sys
from collections import Counter

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np
from a2cubed_rank_two import protected


def main(defs, sets, out, m):
    row, tor, *o = map(int, m.split(":"))
    f = rf.load(defs, row, o[0] if o else 0, tor)
    st = rt.Study(f)
    st.up()
    want = json.load(open(sets, encoding="utf8"))[0]["d, u >= 1e16"]["best"][2]
    stat, keep = Counter(), {}
    for seed in range(3):
        st.pick(np.random.default_rng(seed))
        st.mass_terms()
        st.light_higgs(150, seed)
        for score, h, s, x, rk in st.found:
            y = protected(st, h, s)
            stat["protected at every order" if y else "up to k = 4 only"] += 1
            od = st.orders(rk)
            tag = (
                "least chosen masses"
                if str(sorted((rt.name(t), k) for t, k in od.items())) == want
                else None
            )
            for t in [tag] * bool(tag) + ["protected H_u"] * bool(y):
                if t in keep and (t != "protected H_u" or keep[t]["score"] <= list(score)):
                    continue
                ex = st.exact(s, x)
                if ex is None:
                    continue
                keep[t] = {
                    "score": list(score),
                    "left (Cartan, roots)": st.left(s),
                    "H_u": list(h),
                    "covector over I": y,
                    "ranks [pairs, k = 0..4]": {k: [n, *z] for k, (n, z) in rk.items() if n},
                    "light up matrix": st.light_top(h, s, x),
                    "|v|^2 {multiplet.component}": {
                        f"{st.v[i][0]}.{st.v[i][1]}": str(v) for i, v in zip(s, ex, strict=True)
                    },
                }
                n, res = rt.forces(od, 99, caps=())
                keep[t]["chosen masses"] = n
                keep[t]["one solution"] = res.get("least number")
    fields = [
        {
            "id": a["id"],
            "sector": a["g"],
            "6 r_B": a["rB"],
            "72 P_R (even part)": a["PR"],
            "types (l1, l2, 2T, 6Y)": a["types"],
            "charges (432, highest colour and weak weight)": a["high"].tolist(),
        }
        for a in f.mult
    ]
    res = {
        "model (row:torsion:order)": f.name,
        "sets seen": dict(stat),
        "sets": keep,
        "up couplings (H_u, Q, u)": [
            [st.H[h], st.Q[q], st.u[u]] for h, q, u in np.argwhere(np.abs(st.Y) > 0).tolist()
        ],
        "fields": fields,
    }
    text = json.dumps(res, default=lambda v: v.item()).replace('{"id"', '\n{"id"')
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        fo.write(text + "\n")
    print(
        dict(stat),
        {
            k: (v["ranks [pairs, k = 0..4]"], v["chosen masses"], v["one solution"])
            for k, v in keep.items()
        },
        round(cm.memory()),
        "MB",
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
