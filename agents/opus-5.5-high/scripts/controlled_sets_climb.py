# ruff: noqa: E501
"""Local search (controlled_sets_support.Search.climb) for the set with the most massive pairs in one content, any symmetry (task controlled-sets).
Run: python FILE LABELS.pkl KEY OUT.jsonl K T TOP LOW SECONDS SEED [FREE] [H_u name]"""

import json
import sys
import time

import controlled_sets_global as cg


def main(labels, key, out, k, t, top, low, seconds, seed, free=30, hu=None):
    s = cg.Global(labels, int(k))
    s.setup_all()
    want = sum(max(a - e - (q == "L"), 0) for q, (a, _, e, _) in s.mass.items())
    nm = [s.c.name[j] for j in s.ct.neu]
    for h in dict.fromkeys(z[2] for z in sorted(s.tb.top, key=lambda z: z[3])):
        if hu and s.c.name[h] != hu:
            continue
        t0 = time.time()
        if not s.higgs(h):
            print("  mu without any vev", s.c.name[h], flush=True)
            continue
        print("  H_u", s.c.name[h], s.tops, "wanted", want, flush=True)
        q = s.climb(int(low), int(top), float(t), float(seconds), seed=int(seed), free=int(free), want=want)
        for z, d in s.eq.items():                                 # the products of F found on the way hold for the next H_u
            if not isinstance(z[0], tuple):
                s.base[z] = d
        if q is None:
            print("  no set at all", flush=True)
            continue
        o = {"key": key, "H_u": s.c.name[h], "tops": s.tops, "low": int(low), "K": int(k), "T": float(t), "top": int(top), "seed": int(seed), "wanted": want, "pairs": sum(map(len, q[2].values())), "vevs": q[2], "on": [nm[z] for z in q[0]],
             "size": [float(x) for x, z in zip(q[1], s.on, strict=True) if z in set(q[0])], "F terms": {s.c.name[j]: [z[0] for z in v] for j, v in q[4].items()}, "U(1) left": s.ct.leftover(q[0]), "seconds": round(time.time() - t0)}
        with open(out, "a") as f:
            f.write(json.dumps(o) + "\n")
        print("  ", {z: v for z, v in o.items() if z not in ("size", "F terms")}, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
