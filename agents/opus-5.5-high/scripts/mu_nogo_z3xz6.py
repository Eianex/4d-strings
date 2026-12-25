# ruff: noqa: E501
"""The charge sum Phi and the question of mu_nogo_pairing.py in the Z3 x Z6 models 2790 (2, 0) and A6 (mu-nogo, second part).

Phi = (A2 + A1 - 8/3 A3) / 2 over all chiral components; it must vanish on all 14 charges for the rule of mu-nogo to apply.
`free`: any pairing of the triplets; `parity`: only pairings even under the matter parity used by z3xz6-2790.
Needs z3xz6_2790.py (branch z3xz6-2790) on the path. Run: python FILE OUT.jsonl SECONDS NAME ...   (2790, A6-0-0, A6-1-2)
"""

import json
import sys
import time
from fractions import Fraction as Fr

import a2cubed_check_models as cm
import numpy as np
import z3xz6_2790 as zz
import z3xz6_labels as lb
import z3xz6_rank as rk
from mu_nogo_pairing import fraction, search


def main(out, seconds, *names):
    for name in names:
        t0, m = time.time(), zz.load(name)
        q, sg = lb.Labels(m.f).free.astype(object), m.sg
        idx = {}
        for w, ids in m.t.items():
            for i in ids:
                idx[int(i)] = [sg * int(x) for x in w[:4]]
        assert len(idx) == len(m.f.f)
        w = np.array([idx[i] for i in range(len(idx))], object)
        su3 = np.array([Fr(int(x) ** 2, 2) for x in w[:, 0]], object)
        su2 = np.array([Fr(int(x) ** 2, 2) for x in w[:, 2]], object)
        y1 = np.array([Fr(2 * int(x) ** 2, 36) for x in w[:, 3]], object)
        a3, a2, a1 = su3 @ q, su2 @ q, y1 @ q
        r = {"model": name, "A3": list(map(str, a3)), "A2 = A3": bool((a2 == a3).all()), "A1 = 5/3 A3": bool((a1 == Fr(5, 3) * a3).all()),
             "Phi = 0": not any(a2 + a1 - Fr(8, 3) * a3)}  # fmt: skip
        f = q.astype(float)
        s = np.abs(f).max(0)
        f, t = f / s, a3.astype(float) / s
        g, a = zz.aligned(m), rk.tensor(m, ("Q", "u", "Hu-"))
        tops = [h for h in range(len(g["Hu+"])) if a[:, :, h].any()]
        assert len(g["Q"]) == len(g["u"]) == 3
        ls = g["L-"]
        d = [(g["D"], g["d"], len(g["D"]), False)]
        more = [([], [], 0, False)]
        for k, (x, y) in rk.types(m).items():
            more.append((x, y, 0, True) if k in ("D0", "W3") else (x, y, min(len(x), len(y)), False))
        more.append((g["E"], g["e"], len(g["E"]), False))
        r |= {"H_u with cubic top": tops, "D, d, L, H_u": [len(g[k]) for k in ("D", "d", "L-", "Hu+")], "H_u": {}}
        for h in range(len(g["Hu+"])):
            hh = g["Hu+"][h]
            v = {"d": search(f, t, hh, ls, d, False, seconds)[0], "sign": search(f, t, hh, ls, d, True, seconds)[0],
                 "part of pairings with the identity": fraction(f, hh, ls, g["D"], g["d"])}  # fmt: skip
            pairs = [*d, *[z for z in more if z[0]], ([x for x in g["Hu+"] if x != hh], ls, len(g["Hu+"]) - 1, False)]
            v["all"] = search(f, t, hh, ls, pairs, True, seconds)[0]
            if h in tops:
                # up matrix with the weak partners of the same weights as the cubic top; no extra Q or u pairs in these models
                up = (g["Q"], g["u"], 3, False, lambda x, z, k=g["Hu-"][h]: (x, z, k))
                v["all and up"] = search(f, t, hh, ls, [*pairs, up], True, seconds)[0]
            r["H_u"][h] = v
        x, rec = zz.parities(m)[0]
        p = zz.Parity(m, x, rec, half=1)
        r["parity"] = {}
        for h in p.hu:
            hh, l2 = g["Hu+"][h], [g["L-"][j] for j in p.hd]
            dd = [([g["D"][i] for i in range(len(g["D"])) if (i in p.Deven) == e], [g["d"][j] for j in b], 0, False) for e, b in ((True, p.deven), (False, p.dodd))]
            dd = [(a, b, len(a), z) for a, b, _, z in dd if a]
            r["parity"][h] = {"d": search(f, t, hh, l2, dd, False, seconds)[0], "sign": search(f, t, hh, l2, dd, True, seconds)[0]}
        with open(out, "a", encoding="utf8") as fo:
            fo.write(json.dumps(r, default=str) + "\n")
        print(json.dumps(r, default=str), round(time.time() - t0), "s", f"{cm.memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]), *sys.argv[3:])
