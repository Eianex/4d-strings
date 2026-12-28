# ruff: noqa: E501, E741
r"""Every hypercharge with three net families of the three-line models of planes_charm_third, not only the stored one (task planes-fraction).

Same backtracking as origin16_hyper, with the weights of three lines.  Imposed: 6Y = 1 on the plane Q, k_Y <= KMAX.  For every solution: least k_Y of its family, u at the points, and the ordinary elements of order 2 that keep one Higgs pair light (planes_charm_z2.Study).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE OUT.json WHICH [STOP [KMAX]]     WHICH = stored (4 models) | list (all third lines of the 27 models)
"""

import json
import sys
import time
from collections import Counter
from fractions import Fraction

import numpy as np
import origin16_hyper as OH
import planes_charm_third as T3
import wminus_hyper as H
import wminus_hyper_all as HA

H.WANT = {k: dict.fromkeys(v, 3) for k, v in H.WANT.items()}                          # three lines: copies are counted one by one


def forms(z):
    p, m, tw, _ = T3.raw(z)
    basis = H.null_int(OH.SM)
    q = np.rint(p @ OH.SM.T).astype(int)
    x = np.rint(6 * p @ basis.T).astype(int)
    net, plane = Counter(), set()
    for a, b, k, t in zip(map(tuple, q.tolist()), x.tolist(), m.tolist(), tw.tolist(), strict=True):
        if a in OH.KD:
            kd, s = OH.KD[a]
            f = tuple(s * y for y in b)
            net[kd, f] += s * k
            if kd == "32" and s == 1 and not t:
                plane.add(f)
    return basis, net, plane


def search(z, stop, kmax):
    basis, net, plane = forms(z)
    s = OH.Bounded(net, basis, stop, kmax)
    assert len(plane) == 1
    e = tuple(v % H.PR for v in OH.eq(next(iter(plane)), 1))
    tot = s.reduce(s.start)
    r = s.key((e,))[0]
    cap = s.run(s.sub(tot, r), (r,)) == "cap"
    return basis, s, cap


def models(which):
    if which == "stored":
        for s in json.load(open(T3.DATA / "planes_charm.json"))["three lines"]:
            yield s["class"], np.array(s["w"]) / 2
        return
    for s in json.load(open(T3.DATA / "origin16.json"))["models"]:
        y = np.array([float(Fraction(v)) for v in s["Y"]])
        w = T3.R.model({"v,a,b": s["v,a,b"], "second": s["second"]})
        for c in T3.lines(w, y):
            if T3.lab16(c) != T3.lab16(0 * c):
                yield s["class"], np.r_[w, c[None]]


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    stop, kmax = int(sys.argv[3]) if len(sys.argv) > 3 else 3000, float(sys.argv[4]) if len(sys.argv) > 4 else np.inf
    out, seen, res = [], set(), Counter()
    for cl, z in models(sys.argv[2]):
        t0 = time.time()
        basis, net, _ = forms(z)
        sig = (cl, tuple(sorted(Counter((k[0], abs(v)) for k, v in net.items() if v).items())), T3.contents(*T3.raw(z)[:3], np.zeros(16))[(0, 0, 0, 0.0), "T"])
        if sys.argv[2] == "list" and sig in seen:
            continue
        seen.add(sig)
        basis, s, cap = search(z, stop, kmax)
        ks = Counter()
        for k in s.found:
            y, ky = HA.least(basis, k)
            ks[ky] += 1
            out.append({"class": cl, "w": np.rint(2 * z).astype(int).tolist(), "Y": [str(v) for v in y], "k_Y": str(ky), "free": len(basis) - len(k), "key": [[str(HA.rational(v)) for v in r] for r in k]})
        res["cap" if cap else "complete", bool(s.found)] += 1
        print(cl, "steps", s.nodes, "stopped" if cap else "complete", "| solutions", len(s.found), {str(a): b for a, b in sorted(ks.items())[:12]}, f"{time.time() - t0:.0f}s", flush=True)
        json.dump(out, open(sys.argv[1], "w"))
    print(dict(res))
