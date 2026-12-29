# ruff: noqa: E501, E741
r"""An exact symmetry of order 3 ALONE (no matter parity) as guard of the proton: complete tests by charges  (task guarded-build, step 3)

Charges as in sixth_susy_triality.py: Q 0, u a, d b, L l, e b - l, H_u -a, H_d -b.  QQQL and uude forbidden at every order, and so is any exchange that makes them, because every value on is neutral under the symmetry.
udd (a + 2 b) and Q L d (b + l) are not both allowed in any pattern kept (checked below); a remnant like baryon triality lets Q L d, L L e, L H_u be there (only L changes) and the right neutrinos have Majorana masses if their charge a - l is 0.
For each string: symmetries with three net families; cubic top; D = 0 with the invariant neutral fields; U(1)s left; pairs without a mass at any order (light Higgs pair apart).
Run: python FILE OUT.json ROWS.json [seconds a string] [indices i,j]
"""
import json
import signal
import sys
import time
from collections import Counter

import numpy as np
from b_plus_l_search import left, load
from guarded_build_triality import Late, ring, symmetries
from sixth_susy_triality import Invariant, pairs


def study(r, keep=40):
    M = load(r)
    _, X, S, cut = symmetries(M)
    c, out, memo, seen = Counter({"symmetries": len(S), "cut": cut}), [], {}, set()
    N, a = M.at["N"], M.at
    tc = [(a["Q+"][i], a["u"][j], a["Hu-"][h]) for i, j, h in M.cubic(a["Q+"], a["u"], a["Hu-"])]
    A = np.concatenate([N, *[a[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")]])
    for pat, z in S:
        p, q, l = pat
        ok = (p + 2 * q) % 3 or ((q + l) % 3 and l % 3)
        if not ok:
            continue
        ch = 2 * (X @ z % 3) % 6
        k = (pat, ch[A].tobytes())
        if k in seen:
            continue
        seen.add(k)
        if not any(ch[i] == 0 and ch[j] == 2 * p % 6 and ch[h] == -2 * p % 6 for i, j, h in tc):
            continue
        c[f"{pat} cubic top"] += 1
        c["cubic top"] += 1
        k = (ch[N] == 0).tobytes()
        if k not in memo:
            v = Invariant(M, ch, [])
            memo[k] = (v.prepare(), left(v)) if len(v.p) and v.solvable() else None
        if memo[k] is None:
            continue
        v, u = memo[k]
        c["D = 0"] += 1
        c["no U(1) left"] += not u
        L = pairs(v, ch, int((p + q) % 3 == 0))
        n = sum(x[3] for x in L)
        maj = v.match(v.table(N[ch[N] == 2 * (p - l) % 6], N[ch[N] == 2 * (p - l) % 6])) if (p - l) % 3 == 0 else 0
        c["every pair massive"] += not n
        c["both"] += not n and not u
        c["both, Majorana"] += not n and not u and maj >= 3
        out.append({"pattern": pat, "z3": z.tolist(), "U(1) left": u, "never massive": n, "which": [x for x in L if x[3]], "Majorana": int(maj), "neutral on": len(v.i)})
    out.sort(key=lambda m: (m["U(1) left"] > 0, m["never massive"], m["U(1) left"]))
    return c, out[:keep]


if __name__ == "__main__":
    D, res, t0, tot = json.load(open(sys.argv[2]))["rows"], [], time.time(), Counter()
    sec = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    for i in map(int, sys.argv[4].split(",")) if len(sys.argv) > 4 else range(len(D)):
        r = D[i]
        signal.signal(signal.SIGALRM, ring)
        signal.alarm(sec)
        try:
            c, o = study(r)
        except Late:
            c, o = Counter({"time": 1}), []
        signal.alarm(0)
        res.append({"row": i, "V": r.get("V", r.get("l")), "kY": r["kY"], "counts": dict(c), "models": o})
        tot["strings"] += 1
        for k in ("time", "cut", "symmetries", "cubic top", "D = 0", "no U(1) left", "every pair massive", "both", "both, Majorana"):
            tot[k] += bool(c.get(k))
        if c.get("symmetries") or c.get("time") or c.get("cut"):
            f = r.get("forces") or {}
            print(i, r["list"], r.get("V", r.get("l")), round(r["kY"], 3), r.get("extra [Q, u, d, H, e]"), sum(r["fractional pairs"].values()) if "fractional pairs" in r else None, "{:.0e}".format(f.get("largest m_S") or 0), dict(c), [(m["pattern"], m["U(1) left"], m["never massive"], m["which"], m["Majorana"]) for m in o[:1]], round(time.time() - t0), flush=True)
        json.dump({"count": dict(tot), "rows": res}, open(sys.argv[1], "w"), separators=(",", ":"), default=int)
    print(dict(tot), round(time.time() - t0), "s")
