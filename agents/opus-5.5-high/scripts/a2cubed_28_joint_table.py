# ruff: noqa: E501
"""Every term of W of content 28 that a vacuum search needs, over all 67 even neutral fields (a2cubed-28-joint).

One flat table: tensor, entry, positions of the vevs (padded with n = 67), exact modulus of a cubic term or 0. Tensors: those of
a2cubed_28_qqql_terms.py (M A Ap B Bp F R mE mL mH mo yu yd ye), the sextet and the weak triplet, W and dW (`dW`: entry = field).
Terms obey every selection rule (`Monomials.present`). Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE OUT.pkl [KM KF]
KM vevs in mass terms, KF in dW (degree of W minus one), Yukawas and triplet couplings up to 6 vevs, direct Q Q Q L and u u d e up to 4.
"""

import pickle
import sys
import time

import a2cubed_28_qqql_terms as qt
import a2cubed_couplings as co
import a2cubed_solve as so
import a2cubed_vacua as av
import numpy as np


def legs(e, km, k3):
    m, g, t, x = e.m, e.m.sets(), e.m.t, e.x
    qa, qb = qt.align(m, g["Q"], t[1, -1, 1, 1]), qt.align(m, g["Q"], t[-1, 0, -1, 1])
    u1, u2 = qt.align(m, g["u"], g["u1"]), qt.align(m, g["u"], g["u2"])
    big = [i for i in g["D"] if (x[i] + x[qa[0]] + x[qb[0]]) % 2 == 0]
    small = [j for j in g["d"] if (x[j] + x[big[0]]) % 2 == 0]
    dl, dh = [j for j in g["d"] if j not in small], [i for i in g["D"] if i not in big]
    d2 = qt.align(m, dl, [j for j in g["d2"] if (x[j] + x[small[0]] + x[u1[0]]) % 2 == 0])
    lm, hd = [i for j, i in enumerate(g["L-"]) if j not in e.hd], [g["L-"][j] for j in e.hd]
    lp = [i for j, i in enumerate(g["L+"]) if j not in e.hd]
    hu, hum = [g["Hu+"][i] for i in e.hu], [g["Hu-"][i] for i in e.hu]
    lu = [y for i, y in enumerate(g["Hu+"]) if i not in e.hu]
    s2 = lambda i: i[0] <= i[1]  # noqa: E731
    b = so.blocks(e)
    return {"M": ([big, small], km), "A": ([qa, qb, big], k3, s2), "Ap": ([g["u"], g["e"], big], k3), "B": ([g["Q"], lm, small], k3),
            "Bp": ([u1, d2, small], k3), "F": ([qa, qb, g["Q"], lm], 4, s2), "R": ([u1, u2, dl, g["e"]], 4), "mE": ([g["E"], g["e"]], km),
            "mL": ([lu, lm], km), "mH": ([hu, hd], km), "mo": ([dh, dl], km), "yu": ([g["Q"], g["u"], hum], k3), "yd": ([g["Q"], dl, hd], k3),
            "ye": ([lp, g["e"], hd], k3), "six": (list(b["six"]), km), "W3": (list(b["W3"]), km)}


def build(path, km=8, kf=9, k3=6):
    t0, e = time.time(), av.Parity(max(km, kf + 1), 1)
    m, n, odd = e.m, len(e.ids), co.Odd(e.m.fl)
    shape, ten, ent, pos, size = {}, [], [], [], []

    def put(name, i, r, s):
        ten.append(name)
        ent.append(i)
        pos.append([*r, *[n] * (10 - len(r))])
        size.append(s)

    for name, a in legs(e, km, k3).items():
        t = qt.terms(e, e.mo, *a)
        shape[name] = t["shape"]
        for i, rows in t["terms"].items():
            for r, s in rows:
                put(name, int(np.ravel_multi_index(i, t["shape"])), r, s)
        print(name, t["shape"], ten.count(name), round(time.time() - t0), "s", flush=True)
    shape["W"], shape["dW"] = (1,), (n,)
    for d in range(3, kf + 2):
        rows = [r for r in e.mo.find((), d).tolist() if e.mo.present((), r)]
        for r in rows:
            s = float(odd.coefficient([co.part(m.f[e.ids[i]]) for i in r])) if d == 3 else 0.0
            put("W", 0, r, s)
            for f in set(r):
                if r.count(f) == 1:                                  # f itself may stay off
                    y = list(r)
                    y.remove(f)
                    put("dW", f, y, s)
        print("W of degree", d, len(rows), round(time.time() - t0), "s", flush=True)
    names = list(shape)
    q, t = m.x.system(e.ids)
    b = so.Vacuum(e, [0], 3)
    out = {"n": n, "names": names, "shape": shape, "ten": np.array([names.index(x) for x in ten], np.int8), "ent": np.array(ent, np.int32),
           "pos": np.array(pos, np.int8), "size": np.array(size), "clash": [(e.ids.index(i), e.ids.index(j)) for i, j in m.x.clash],
           "q": q, "t": t, "Dq": b.q, "Dt": b.t, "top": [m.sets()["Hu-"][i] for i in e.hu].index(121), "km": km, "kf": kf}
    print("terms", len(ten), "table rank", np.linalg.matrix_rank(b.q))
    with open(path, "wb") as fh:
        pickle.dump(out, fh)


if __name__ == "__main__":
    build(sys.argv[1], *map(int, sys.argv[2:]))
