# ruff: noqa: E501, E741
r"""For the strings kept by asym_planes2_close.py (quarks; with the word forces: only those whose forces can join too): matter parities that keep the allowed pair of origins, D = 0 and masses for all extra pairs  (task asym-planes-2, part 13)

All elements of order 2 with the classes of matter parity are listed (the list is cut by the clock and says so).
Run: python FILE SCAN.json CLOSE.json OUT.json [seconds per hypercharge [forces]]
"""
import json
import sys
import time

import numpy as np
from asym_planes2_strings import String
from asym_planes2_target import couplings
from asym_planes_all import Cone
from asym_planes_flat import flat
from asym_planes_proton import CLOCK, MIRROR, Stop, elements, higgs, prepare

if __name__ == "__main__":
    scan, need = (json.loads(open(f).read()) for f in sys.argv[1:3])
    sec = float(sys.argv[4]) if len(sys.argv) > 4 else 60
    good = [r for r in need["strings"] if (r["quarks, top with 1 vev"] or r["quarks, top with 3 vevs"]) and (len(sys.argv) < 6 or r["joined at 1/a"])]
    six, other = {"TU 3", "TT 3"}, {"TT 1", "UT 3", "TU 3", "TT 3"}
    out = []
    for r in sorted(good, key=lambda r: (r["kY"], -r["down"].get("TU 3", 0))):
        s = scan[r["case"]][r["kind"]]
        S = String(r["case"], s["x"], r["w"])
        st, on, A, R, f = prepare(r["case"], s, np.array(r["w"]))
        X, ids = S.st["N"], {id(v) for v in S.N}
        tried, done, keep, cut = set(), 0, [], False
        t0 = time.time()
        CLOCK[0] = t0 + sec
        rng = np.random.default_rng(0)
        try:
            for z in elements(st, R, f, 2, 1, 0):
                if not higgs(st, z, 2, 1):
                    continue
                for t in range(1 if not z.size() else 4):
                    chi = (z.p + (rng.integers(2, size=z.size()) @ z.G if t else 0)) % 2
                    live = [i for i, x in enumerate(X) if id(x) in ids and x[0] @ chi % 2 == 0]
                    key = tuple(live)
                    if key in tried or not live:
                        continue
                    tried.add(key)
                    if time.time() > CLOCK[0]:
                        raise Stop
                    yes, sup = flat(np.array([X[i][1] for i in live]), S.A)
                    if not yes:
                        continue
                    done += 1
                    live = [live[i] for i in sup]
                    up = {f"{x} {len(v)}" for x, v in couplings(S, X, live, chi, 2, 1, "u", "H_u", -1, 3)}
                    dn = {f"{x} {len(v)}" for x, v in couplings(S, X, live, chi, 2, 1, "d", "L or H_d", 1, 3)}
                    if not (up & six and dn & other or up & other and dn & six):
                        continue
                    cone, light = Cone(np.array([X[i][1] for i in live])), {}
                    for a, b in MIRROR:
                        if a in st and b in st:
                            M = np.array([[cone(p + q) for _, q, *_ in st[b]] for _, p, *_ in st[a]]) * rng.normal(size=(len(st[a]), len(st[b])))
                            light[a] = len(st[b]) - int(np.linalg.matrix_rank(M, tol=1e-9))
                    keep.append({"delta": chi.tolist(), "light": light, "up": sorted(up), "down": sorted(dn), "live": len(live)})
        except Stop:
            cut = True
        CLOCK[0] = 1e18
        full = [k for k in keep if not any(k["light"].values())]
        out.append({**{k: r[k] for k in ("case", "kind", "kY", "w", "plane triangle", "confining")}, "list cut": cut, "with D = 0": done, "with both couplings": len(keep), "and no massless pair": len(full), "deltas without massless pair": [k["delta"] for k in full], "best": sorted(full or keep, key=lambda k: (sum(k["light"].values()), -k["live"]))[:3]})
        o = out[-1]
        print(r["case"], r["kind"], r["kY"], r["plane triangle"], "cut" if cut else "complete", done, len(keep), len(full), [(k["light"], k["down"], k["up"], k["live"]) for k in o["best"]][:1], round(time.time() - t0), flush=True)
        with open(sys.argv[3], "w") as fh:
            json.dump(out, fh)
