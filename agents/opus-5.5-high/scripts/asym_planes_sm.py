# ruff: noqa: E501, E731, E741
r"""The string A5^4 D4 a, kind 16, k_Y = 5/3: all residual Z2 with the classes of matter parity, D = 0, masses, and the first terms of every coupling  (task asym-planes, part 6)

Kinds only (three copies each).  Rule written before looking: the vacuum with most directions on, then most states on, then the first in the list.
With PROTON.json (output of asym_planes_proton.py) only the element stored there for the same hypercharge is studied, not the whole list.
k = least number of vevs allowed by the gauge charges; no coefficient, no F = 0.
Run: python FILE CONFINED.json SCAN.json INDEX OUT.json [h l N [number of the class pattern, 0 = the rule [PROTON.json]]]
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from asym_planes_all import Cone
from asym_planes_flat import flat
from asym_planes_free import content
from asym_planes_model import Monomials
from asym_planes_proton import MIRROR, PATTERNS, elements, higgs, prepare


def vacua(o, s, N, h, l, stored=None):
    st, on, A, S, f = prepare(o["case"], s, np.array(o["w"]))
    V = np.array([n for n, _ in on])
    P = np.array([p for _, p in on])
    seen = {}
    if stored is not None:
        m = V @ stored % N == 0
        seen[m.tobytes()] = (stored, np.flatnonzero(m))
    for z in elements(st, S, f, N, h, l) if stored is None else ():
        if not higgs(st, z, N, h):
            continue
        for t in itertools.product(range(N), repeat=z.size()):
            chi = (z.p + np.array(t, int) @ z.G) % N
            m = V @ chi % N == 0
            seen.setdefault(m.tobytes(), (chi, np.flatnonzero(m)))
    out, memo = [], {}
    for chi, idx in seen.values():
        q = np.unique(np.round(P[idx], 9), axis=0)
        yes, sup = flat(q, A)
        if not yes:
            continue
        q = q[sup]
        if q.tobytes() not in memo:
            memo[q.tobytes()] = Cone(q)
        cone, light = memo[q.tobytes()], {}
        rng = np.random.default_rng(0)
        for a, b in MIRROR:
            if a in st and b in st:
                M = np.array([[cone(p + r) for _, r, *_ in st[b]] for _, p, *_ in st[a]]) * rng.normal(size=(len(st[a]), len(st[b])))
                light[a] = len(st[b]) - int(np.linalg.matrix_rank(M, tol=1e-9))
        out.append((int(np.linalg.matrix_rank(q, tol=1e-6)), len(q), chi, q, light))
    return st, len(seen), out


if __name__ == "__main__":
    o = json.loads(open(sys.argv[1]).read())[int(sys.argv[3])]
    s = json.loads(open(sys.argv[2]).read())[o["case"]][o["kind"]]
    h, l, N = (int(v) for v in sys.argv[5:8]) if len(sys.argv) > 5 else (1, 0, 2)
    stored = None
    if len(sys.argv) > 9:
        p = next(p for p in json.loads(open(sys.argv[9]).read()) if (p["case"], p["kind"], p["w"]) == (o["case"], o["kind"], o["w"]))
        stored = np.array(p["patterns"][next(a for a, v in PATTERNS.items() if v == (N, h, l))]["best"][2])
    st, tried, vac = vacua(o, s, N, h, l, stored)
    print("sets of neutral states", tried, "with D = 0", len(vac), "(rank, massless pairs of kinds):", dict(Counter((v[0], str(v[4])) for v in vac)))
    vac = [v for v in vac if not any(v[4].values())]
    key = lambda v: str([[int(m @ v[2] % N) for m, *_ in st[a]] for a in ("H_u", "L or H_d", "d", "~d") if a in st])
    first = key(max(vac, key=lambda v: (v[0], v[1])))
    order = [first, *sorted({key(v) for v in vac} - {first})]
    print("class patterns of H_u, doublets, d, ~d:", [(k, sum(key(v) == k for v in vac)) for k in order])
    vac = [v for v in vac if key(v) == order[int(sys.argv[8]) if len(sys.argv) > 8 else 0]]
    rk, n, chi, q, light = max(vac, key=lambda v: (v[0], v[1]))        # max keeps the first
    full, A, S, nm = content(o, s)
    sect = {a: [x for x, _ in v] for a, v in full.items()}
    cl = {a: [int(m @ chi % N) for m, *_ in v] for a, v in st.items()}
    print("chosen: rank", rk, "states on", n, "sectors and classes", {a: [f"{x}:{c}" for x, c in zip(sect[a], cl[a], strict=True)] for a in cl if a != "N"})
    out = {"case": o["case"], "kind": o["kind"], "kY": o["kY"], "w": o["w"], "x": s["x"], "delta": chi.tolist(), "rank": rk, "on": n, "confining": nm, "sectors:classes": {a: [f"{x}:{c}" for x, c in zip(sect[a], cl[a], strict=True)] for a in cl if a != "N"}}
    mono, cone = Monomials(q), Cone(q)
    half = [(a, b) for a in full for b in full if a.startswith("(") and b.startswith("(") and a < b]
    for a, b in half:
        M = np.array([[cone(p + r) for _, r in full[b]] for _, p in full[a]])
        R = M * np.random.default_rng(1).normal(size=M.shape)
        out["half charges " + a + " x " + b] = [*M.shape, int(np.linalg.matrix_rank(R, tol=1e-9))]
        print("half-charged", a, b, M.shape, "rank", out["half charges " + a + " x " + b][2])
    for a, b in MIRROR:
        if a in st and b in st:
            out[a] = [[mono(p + r) for _, r, *_ in st[b]] for _, p, *_ in st[a]]
            print("mass", a, "classes", cl[a], b, cl[b], out[a], flush=True)
    H, L = "L or H_d", "L or H_d"
    for t, three, want in (("Q u H_u", ("Q", "u", "H_u"), (0, h, -h)), ("Q d H_d", ("Q", "d", H), (0, -h, h)), ("e L H_d", ("e", L, H), (-l - h, l, h)), ("u d d", ("u", "d", "d"), (h, -h, -h)), ("Q d L", ("Q", "d", L), (0, -h, l)), ("L L e", ("e", L, L), (-l - h, l, l)), ("L H_u", (L, "H_u"), (l, -h)),
                           ("Q Q Q L", ("Q", "Q", "Q", L), (0, 0, 0, l)), ("u u d e", ("u", "u", "d", "e"), (h, h, -h, -l - h)), ("L H_u L H_u", (L, L, "H_u", "H_u"), (l, l, -h, -h))):
        r = {}
        for ch in itertools.product(*[[i for i, c in enumerate(cl[a]) if c == x % N] for a, x in zip(three, want, strict=True)]):
            r[" ".join(f"{sect[a][i]}{i}" for a, i in zip(three, ch, strict=True))] = mono(sum(st[a][i][1] for a, i in zip(three, ch, strict=True)))
        v = [k for k in r.values() if k is not None]
        out[t] = {"least": min(v) if v else None, "all": r}
        print(t, "least", out[t]["least"], r if len(r) < 13 else dict(Counter(r.values())), flush=True)
    with open(sys.argv[4], "w") as fh:
        json.dump(out, fh, indent=1)
