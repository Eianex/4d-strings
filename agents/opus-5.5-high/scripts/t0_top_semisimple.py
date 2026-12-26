# ruff: noqa: E501
"""Full-rank semisimple points of the class E6^3 A2^2 with two E6 and two A2 exchanged (task t0-top).

The untwisted gauge algebra is E6 (level 1) x E6 (level 2) x A2 (level 2), broken by the shift h.  By Borel - de Siebenthal
an inner automorphism leaves a semisimple group only at a vertex of the alcove: E6 -> E6 (mark 1, three centre elements),
SU(6) x SU(2) (mark 2) or SU(3)^3 (mark 3); A2 -> A2.  On the exchanged pair h = (v, v) / 2 with v such a vertex (a pair
root survives, symmetric or antisymmetric, iff its pairing with v is an integer).

  list                     every vertex with every centre element: order of the shift and level matching for N = 6, 12, 18
  run RIGHT TYPE           engine run (R1120) of one level-matched class; RIGHT = Z6I-swap | Z6II-swap; stored in /tmp/t0-top
  read FILE ...            group, matter by highest weights, net content, anomaly tensors
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ...
"""

import itertools
import pickle
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import a2_11_build as ab
import a2_11_read as rd
import a2_11_second as sec
import a2cubed_lattices as al
import numpy as np

from strings4d import front_a3 as fa
from strings4d import front_a29 as f29

OUT = Path("/tmp/t0-top")
MARK = {"E6": (None, 1), "A5A1": (1, 2), "A2^3": (3, 3)}  # node (Bourbaki, from 0) and its mark


def shift(t1, c1, t2, c2, c3):
    g = sec.gens()
    inv = np.linalg.inv(al.cartan("6"))

    def vertex(t, c):
        k, m = MARK[t]
        return c * g["6"] + (sec.frac([inv[k]]) / m if k is not None else 0 * g["6"])

    v1, v2 = vertex(t1, c1), vertex(t2, c2) / 2
    return sec.put({0: v1, 1: v2, 2: v2, 3: c3 * g["2"] / 2, 4: -c3 * g["2"] / 2})


def classes(orb):
    for t1, t2 in itertools.product(MARK, repeat=2):
        for c1, c2, c3 in itertools.product(range(3), repeat=3):
            h = shift(t1, c1, t2, c2, c3)
            pair = h * orb.gl * orb.ambient.T
            order = int(np.lcm.reduce([int(x.q) for x in pair]))
            n = int(np.lcm(order, 6))
            n2 = (h * orb.gl * h.T)[0]
            yield (t1, c1, t2, c2, c3), n, n2, (n * n2 / 2).is_integer, h


def listing():
    orb = sec.base("Z6I-swap")
    tab = {}
    for name, n, n2, ok, _ in classes(orb):
        # centre: c3 is glued to the right lattice and (c1, c2) ~ (c1 + 1, c2 + 2), so only c1 + c2 mod 3 is left; it is
        # absorbed by the Weyl group when one of the two vertices is SU(3)^3
        z = (name[1] + name[3]) % 3 if "A2^3" not in (name[0], name[2]) else 0
        tab.setdefault((name[0], name[2], min(z, -z % 3)), Counter())[n, str(n2 % 1), ok] += 1
    for k, v in tab.items():
        print(k, "matched" if any(x[2] for x in v) else "NOT matched", dict(v))


def run(right, t1, c1, t2):
    t0 = time.time()
    orb = sec.base(right)
    h = shift(t1, int(c1), t2, 0, 0)
    n2 = (h * orb.gl * h.T)[0]
    assert (3 * n2).is_integer
    x = list(h * orb.ambient.inv())
    m = fa.Orbifold(6, orb.gram_l, orb.gram_r, orb.A, [Fr(int(y.p), int(y.q)) for y in x], orb.phiL, orb.phiR, orb.v)
    chars = f29.lift_characters(m)
    m.lift_z = {d: [Fr(v, 2) for v in vals] for d, vals in chars.items() if any(vals)}
    res = {"right": right, "N": 6, "v": (t1, c1, t2), "I": m.I.basis * orb.ambient, "gl": orb.gl, "spec": {}, "below": {}, "closure": None}
    for a in range(6):
        res["spec"][a] = m.sector(a)
        print(right, t1, c1, t2, "sector", a, sum(res["spec"][a].values()), f"[{time.time() - t0:.0f} s]", flush=True)
    res["closure"] = m.closure_defect([(a, b) for a in range(4) for b in range(6)])
    print("closure", res["closure"], f"[{time.time() - t0:.0f} s]", flush=True)
    (OUT / f"ss_{right}_{t1}_{c1}_{t2}.pkl").write_bytes(pickle.dumps(res))


def dims(r, w):
    return rd.show(w, r)


def read(f):
    res = pickle.loads(Path(f).read_bytes())
    r = rd.Reader(res)
    print("=====", res["right"], res["v"], r.name(), "closure", res["closure"])
    allf, tot = Counter(), {}
    for a in range(6):
        by = {}
        for (ch, rr), k in r.left.get(a, {}).items():
            by.setdefault(rr, Counter())[ch] += k
            allf[ch] += k
        for rr, c in sorted(by.items()):
            d = r.decompose(c)
            tot[a, rr] = d
            print("  sector", a, "r", [str(x) for x in rr], " + ".join(f"{k} {dims(r, w)}" for (w, _), k in sorted(d.items(), reverse=True)))
    net = Counter(allf)
    for q, k in allf.items():
        net[tuple(-x for x in q)] -= k
    net = {q: k for q, k in net.items() if k > 0}
    print("  left-handed fermions", sum(allf.values()), "net chiral states", sum(net.values()))
    rd.anomalies(r, allf)


if __name__ == "__main__":
    if sys.argv[1] == "list":
        listing()
    elif sys.argv[1] == "run":
        run(*sys.argv[2:])
    else:
        for f in sys.argv[2:]:
            read(f)
