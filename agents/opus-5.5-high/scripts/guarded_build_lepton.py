# ruff: noqa: E501, E741
r"""Lepton number modulo 3 in V = (17, 0, 43, 73, 72, 1): is D = 0 possible, and is a U(1) left, with only its invariant neutral fields on?  (task guarded-build, step 3)

A matter parity on top can only switch more fields off, so a U(1) left here is left there too.
Run: python FILE OUT.json ROWS.json INDEX
"""
import json
import sys
from collections import Counter

from b_plus_l_search import left, load
from guarded_build_triality import symmetries
from sixth_susy_parity import Even

if __name__ == "__main__":
    r = json.load(open(sys.argv[2]))["rows"][int(sys.argv[3])]
    M = load(r)
    _, X, S, cut = symmetries(M)
    n, seen, out = Counter(), {}, []
    for pat, z in S:
        odd = X @ z % 3 != 0
        k = (pat, odd[M.at["N"]].tobytes())
        if k in seen:
            continue
        v = Even(M, odd, [])
        ok = bool(len(v.p) and v.solvable())
        u = left(v.prepare()) if ok else None
        seen[k] = 1
        n[f"{pat} D = 0 {ok}, U(1) left {u}"] += 1
        out.append({"pattern": pat, "z3": z.tolist(), "neutral on": int((~odd[M.at["N"]]).sum()), "D = 0": ok, "U(1) left": u})
    print(r["V"], "symmetries", len(S), "cut", cut, dict(n))
    json.dump({"V": r["V"], "count": dict(n), "rows": out[:20]}, open(sys.argv[1], "w"), separators=(",", ":"), default=int)
