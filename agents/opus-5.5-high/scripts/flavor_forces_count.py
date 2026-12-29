# ruff: noqa: E501, E741
r"""Which strings whose forces can meet allow rank-three quark and lepton couplings with one light Higgs pair  (task flavor-forces, step 2a)

For every string: kinds of Q, u, d, e, doublets with their sector (U = planes, T0, T1, T2 = points), and the origins of the three Yukawa matrices with 0 and 1 vev (exact tensors) and with 3 and 4 vevs (charges only).
Two counts per string: `possible`, with the light fields generic; the masses come later.
Run: python flavor_forces_count.py SCAN2.json FORCES.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from asym_planes2_strings import NAME
from relations15_strings import Neutral, chosen, key

LIST = {("A5^4D4 c", 28), ("A5^4D4 c", 45), ("A7^2D5^2 a", 58), ("A7^2D5^2 b", 55), ("A7^2D5^2 a", 66), ("A7^2D5^2 b", 38), ("A7^2D5^2 c", 5)}
DROP = {"A1+A3+A3"}                                                    # c 5 with this confining group is out (R9893)


def rows(scan, forces):
    for r in chosen(forces):
        if (r["case"], r["kind"]) in LIST and r["confining"] not in DROP and r["kY"] > 3:
            yield r, Neutral(r["case"], scan[r["case"]][r["kind"]]["x"], r["w"])


def origins(N, a, b, c):
    """Counter {(vevs, sectors of a and b)} of the couplings a b c with 0 or 1 vev, c fixed for quarks (one kind of Q)."""
    st, S = N.s.st, N.X
    at = Counter()
    for v in S:
        at[key(v[1])] += 1
    out = Counter()
    for x in st.get(a, []):
        for y in st.get(b, []):
            for z in st[c]:
                q = x[1] + y[1] + z[1]
                s = " ".join(NAME[t[2]] for t in (x, y, z))
                if np.abs(q).max() < 1e-5:
                    out["0 vevs: " + s] += 1
                k = at.get(key(-q), 0)
                if k:
                    out["1 vev: " + s] += k
    return out


if __name__ == "__main__":
    scan, out = json.loads(open(sys.argv[1]).read()), []
    for r, N in rows(scan, sys.argv[2]):
        st = N.s.st
        k = {a: dict(Counter(NAME[v[2]] for v in t)) for a, t in st.items() if a != "N"}
        o = {n: dict(origins(N, *f)) for n, f in {"up (u H_u Q)": ("u", "H_u", "Q"), "down (d H_d Q)": ("d", "L or H_d", "Q"), "lepton (L H_d e)": ("L or H_d", "L or H_d", "e")}.items()}
        out.append({"case": r["case"], "kind": r["kind"], "kY": r["kY"], "w": r["w"], "confining": r["confining"], "neutral": dict(Counter(NAME[s] for s in N.sec)), "kinds": k, "origins": o})
        print(r["case"], r["kind"], r["kY"], r["confining"], "N", out[-1]["neutral"], "\n  ", k, "\n  ", *[f"{a}: {b}\n  " for a, b in o.items()], flush=True)
    json.dump(out, open(sys.argv[3], "w"))
