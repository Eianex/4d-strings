"""Orbit 0, h = sigma (-1)^F e(p.delta): the classes without charged moduli (r = 0).

For each class and torsion s: tachyons, gravitini, massless spectrum, three-family readings with
k_Y/k_2 = 5/3 (Design.readings), the cubics of h with untwisted scalars (Currents.cubics) and the
cubics allowed by the rules (rule_count).

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python .../e6_orbit0_rigid.py ORB0.pkl OUT.json
[--minutes T]     (half an hour, one process)
"""

import argparse
import itertools
import json
import time
from collections import Counter

import e6_frozen_cubic as cu
import e6_frozen_design as fd
import e6_frozen_moduli as fm
import verify_frozen_hamiltonian as v

FAST = [(0, 1), (2, 1), (1, 1), (3, 1), (1, 0), (2, 0), (3, 0), (0, 0)]


def model(design, d, s):
    m = v.FrozenModel(design.st.orb, d, s)
    if any(m.states(b, al, below=True)[0] for b, al in FAST):
        return None
    st, _ = m.run()
    w, sc, ve = v.weyl(st, -3), v.table(st, 0), v.table(st, 1)
    rules = cu.rule_count(st)
    return {"fermions": w.total(), "scalars": sc.total(), "neutral": sc[(0,) * 14],
            "N_b - N_f": sc.total() + ve.total() + 4 - 2 * w.total(),
            "gravitini": sum(m.gravitini().values()),
            "cubics h h untwisted": len(cu.Currents(m, design.gi).cubics()),
            "twisted cubics allowed": sum(n for k, n in rules.items() if (0, 0) not in k),
            "readings with three families": len(design.readings(w, d))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit")
    ap.add_argument("out")
    ap.add_argument("--minutes", type=float, default=120)
    args = ap.parse_args()
    end = time.time() + 60 * args.minutes
    design = fd.Design(args.orbit)
    c = fm.Classes(fm.Setup(design.st.orb))
    shifts = [tuple(map(int, c.d[j])) for js in c.members.values() for j in js]
    todo = [x[0] for x in design.classes(shifts) if design.scalars3(x[0]) == 0]
    todo.sort(key=lambda d: not design.rules(d))
    kinds, tachyon, done = {}, Counter(), 0
    for d in todo:
        if time.time() > end:
            break
        res = {s: model(design, d, s) for s in (1, -1)}
        done += 1
        tachyon[sum(x is None for x in res.values())] += 1
        for s, x in res.items():
            if x:
                key = json.dumps(x)
                kinds.setdefault(key, []).append(["".join(map(str, d)), s])
    out = {"classes": len(todo), "with an allowed F": sum(bool(design.rules(d)) for d in todo),
           "computed": done, "torsions with tachyons: classes": dict(tachyon),
           "models": [{**json.loads(k), "shifts": x} for k, x in kinds.items()]}
    with open(args.out, "w") as f:
        json.dump(out, f, indent=1)
    for x in itertools.chain([{k: y for k, y in out.items() if k != "models"}], out["models"]):
        print(x)


if __name__ == "__main__":
    main()
