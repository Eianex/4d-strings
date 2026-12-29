# ruff: noqa: E501, E741
r"""U(1)s that NO supersymmetric vacuum of a string can break; baryon and lepton number in A7^2 D5^2 c 5 (k_Y = 14/3, A1+A3+A3)  (task relations-16)

D = 0 can keep some neutral fields off in every vacuum.  Charges orthogonal to all fields that can be on are then unbroken in every vacuum.
part 1: strings where fields are always off, and the operators forbidden there to all orders of the vevs.
part 2: in c 5 (or the case given), charges b and l inside that unbroken group: b = 1/3, -1/3, -1/3 on Q and on ALL kinds of u and d, zero on H_u, H_d;
        table of b - l and l for every kind; light surplus of every group of equal charges; charges of the neutral fields that are off.
Run: python relations16_left.py SCAN2.json FORCED.json OUT.json
"""
import json
import sys

import numpy as np
from asym_planes2_forces import NAMES
from asym_planes_all import second
from asym_planes_lattice import algebra, states
from relations16_forced import Case
from scipy.linalg import null_space


def left(c, case, x):
    """(fields that can be on, basis of the unbroken charges orthogonal to every root)."""
    on = c.on()
    allp = np.array([v[1] for t in c.s.st.values() for v in t])
    _, sv, vt = np.linalg.svd(allp, full_matrices=False)
    r, k, _ = states(case.split()[0], second(case), [np.array(v) for v in x])
    R = np.vstack([q for _, q in algebra(r[k == 0])])
    return on, null_space(np.vstack([c.p[on], R, null_space(vt[sv > 1e-6]).T]), rcond=1e-7).T


def hyper(a):
    b = a.strip("~")
    v = NAMES[b][1] if b in NAMES else float(b.split(" ")[1])
    return (-v if a[0] == "~" else v) / 6


def charge(G, idx, want):
    """The combination with the values asked: (coefficients, error, how many combinations are left free)."""
    I = [idx[k] for k in want]
    s = np.linalg.lstsq(G[I], np.array(list(want.values())), rcond=None)[0]
    return s, float(np.abs(G[I] @ s - np.array(list(want.values()))).max()), G.shape[1] - int(np.linalg.matrix_rank(G[I], tol=1e-6))


def numbers(c, on, Z):
    """b - l and l: b - l as asked on quarks and Higgs, l = -(b - l) on the doublets of the last group (the leptons) and zero on quarks and Higgs."""
    st = c.s.st
    kinds = [(a, i, v) for a, t in st.items() if a != "N" for i, v in enumerate(t)]
    G = np.c_[np.array([v[1] @ Z.T for _, _, v in kinds]), [hyper(a) for a, _, _ in kinds]]
    idx = {(a, i): n for n, (a, i, _) in enumerate(kinds)}
    base = {("Q", 0): 1 / 3} | {(a, i): -1 / 3 for a in "ud" for i in range(len(st[a]))} | {("H_u", 0): 0.}
    s, e, free = charge(G, idx, base)
    X = G @ s
    # light u: the kind whose mirror mass is forbidden; it has the up Yukawa coupling with H_u 0
    lep = [i for i in range(len(st["L or H_d"])) if abs(X[idx["L or H_d", i]] + 1) < 1e-6]
    lu = [i for i in range(len(st["u"])) if c.cone(on)(st["Q"][0][1] + st["u"][i][1] + st["H_u"][0][1]) is not None]
    s2, e2, free2 = charge(G, idx, {("Q", 0): 0., ("H_u", 0): 0.} | {("u", i): 0. for i in lu} | {("d", i): 0. for i in range(len(st["d"]))} | {("L or H_d", i): 1. for i in lep})
    Y = G @ s2
    tab = {}
    for (a, i, _), x, y in zip(kinds, X, Y, strict=True):
        tab.setdefault(f"{a}: b - l = {x:.4g}, l = {y:.4g}".replace("-0,", "0,"), []).append(i)
    off = [i for i in range(len(c.p)) if i not in on]
    q = c.p[off] @ Z.T
    return {"errors": [e, e2], "free combinations": [free, free2], "u kinds with the up coupling": lu, "table": tab, "neutral fields always off (b - l, l)": sorted({(round(float(a), 4) + 0., round(float(b), 4) + 0.) for a, b in zip(q @ s[:-1], q @ s2[:-1], strict=True)})}


if __name__ == "__main__":
    scan, forced, out, seen = json.loads(open(sys.argv[1]).read()), json.loads(open(sys.argv[2]).read()), [], set()
    for o in forced:
        k = (o["case"], o["kind"], o["kY"], o["confining"], o["all"])
        if not o["D = 0"] or o["confining"] == "none" or "pairs" not in o or o["can be on"] == o["neutral"] or k in seen:
            continue
        seen.add(k)
        x = scan[o["case"]][o["kind"]]["x"]
        c = Case(o["case"], x, o["w"], o["all"])
        on, Z = left(c, o["case"], x)
        r = {k: o[k] for k in ("case", "kind", "kY", "w", "confining", "all", "neutral", "can be on")} | {"unbroken U(1)s, hypercharge apart": len(Z) - 1, "forbidden to all orders": [a for a, v in o["operators allowed"].items() if v is False]}
        if o["case"] == "A7^2D5^2 c":
            r["numbers"] = numbers(c, on, Z)
        out.append(r)
        print(json.dumps({k: v for k, v in r.items() if k != "w"}, indent=1), flush=True)
    json.dump(out, open(sys.argv[3], "w"))
