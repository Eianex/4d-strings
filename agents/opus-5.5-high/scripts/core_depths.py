# ruff: noqa: E501, E741
r"""CORE-47: is there one string with nothing turned below zero, a turn of the right side only, three families and good hypercharge?  (report core-depths.md, R11620 to R11639)

hand     : turns that keep one supercharge of each kind, by order, with det(1 - g); what the pure right lattice must be; largest number of forces with nothing turned below zero, by left lattice
series   : forces added by one left state below zero, by class of charge (Eisenstein series of core_least.Weil on the 108 classes of the left lattice)
tally    : DIR with the outputs LIST.out of core_depths.cpp: shifts by number n of steps below zero, forces, check of the sum rule on every shift; writes DIR/LIST.z.l (n = 0) and LIST.one.l (n = 1)
families : DIR with the outputs LIST.z.s and LIST.one.s of sixth_lattices_scan.cpp (KMAX 6, free directions printed, first up mass not asked): three families, k_Y, groups
best     : the string (22, 22, 126, 15, 15) on N(E6^4) minus an A2: depths by a second program, families, forces, orders of the masses

The lists of shifts are those of sixth_susy_scan.py (N(E6^4)-A2, E8 x E8 x E6) and sixth_lattices_*.py; they are made again with
  python nosusy_e6_list.py scan LIST.json  (key "sm") | python sixth_lattices_a2.py OUT | python sixth_lattices_d4.py IN ; ./orbits IN > OUT | the same with sixth_lattices_a5.py IN [A4|A5|D3] and low_ky2_a4.py IN
Tables: python sixth_lattices_engine.py NAME OUT.tab ; ./core_depths OUT.tab < LIST > LIST.out
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_depths.py hand | series | tally DIR | families DIR | best
"""
import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent.parent / "data"
LISTS = {"e8": "E8 x E8 x E6", "e6": "N(E6^4)-A2", "d4": "N(D4^6)-A2", "a2": "N(A2^12)-A2", "a5": "N(A5^4 D4)-A2, hidden SU(5)", "a55": "N(A5^4 D4)-A2, hidden SU(6)", "a53": "N(A5^4 D4)-A2, hidden SU(4)", "a4": "N(A4^6)-A2, hidden SU(5)"}
COXETER = {"e8": 30, "e6": 12, "d4": 6, "a2": 3, "a5": 6, "a55": 6, "a53": 6, "a4": 5}
FIXED = 18
BEST = (22, 22, 126, 15, 15)


def added(m, j, E, f):
    """Forces added by one left state below zero: power m of the turn, class j of L*/L (0 or not), energy E/6, phase f/6 under g.  Values of 'series'."""
    if m == 0:
        return Q(4 + (f % 2 == 0), 3)
    if m == 1:
        return {-1: Q(1, 3), -2: Q(4, 3), -3: Q(3), -4: Q(16, 3), -5: Q(8), -6: Q(12)}[E]
    if m == 2:
        even = f % 2 == 0
        return {-2: Q(4 + even, 3), -4: Q(11 if even else 16, 3), -6: Q(15 if even else 12)}[E]
    return {-2: Q(4, 3), -3: Q(2 if f == 3 else 3), -5: Q(8), -6: Q(16 if f == 0 else 12)}[E]


def rows(path):
    for l in open(path):
        a = l.split("|")
        H = {tuple(map(int, x.split(":")[0].split(","))): int(x.split(":")[1]) for x in a[4].split()}
        yield tuple(map(int, a[0].split())), int(a[1]) + 22, tuple(map(int, a[2].split())), tuple(map(int, a[3].split())), H


def steps(d):
    return d[0] + d[1] // 2 + d[2] // 3


def forces(H):
    """18 + the sum over all left states below zero; the turned classes 4 and 5 double 2 and 1, both classes j = 1, 2 double the unturned one."""
    return FIXED + sum((1 if k[0] == 3 else 2) * n * added(*k) for k, n in H.items())


def hand():
    from math import gcd
    print("turns (0, a, b, c)/n with a + b + c = 0 mod n and whole characteristic polynomial; det(1 - g) on the turned planes")
    for n in (2, 3, 4, 5, 6, 7, 8, 9, 10, 12):
        res = {2: {}, 3: {}}
        for a, b in itertools.product(range(n), repeat=2):
            t = [x for x in (a, b, (-a - b) % n) if x]
            if len(t) < 2 or gcd(gcd(*t), n) != 1:
                continue
            ev = Counter([*t, *[n - x for x in t]])
            if any(Counter({k * u % n: m for k, m in ev.items()}) != ev for u in range(1, n) if gcd(u, n) == 1):
                continue
            key = min(tuple(sorted(min(x * u % n, -x * u % n) for x in t)) for u in range(1, n) if gcd(u, n) == 1)
            res[len(t)][key] = round(float(np.prod([4 * np.sin(np.pi * x / n)**2 for x in t])))
        ok = {k for k, d in res[2].items() if d > 1}
        print(f"  order {n}: two planes turned (D = 6) {res[2] or '-'}, a lattice exists for {sorted(ok) or 'none'}; three planes turned (D = 4) {res[3] or '-'}")
    print("nothing turned below zero, with or without right momentum: forces = 18 + sum over the 2 (h - 3) vectors of norm 4/3 of the unturned class, 5/3 or 4/3 each; colour and weak force apart need 22 + 6 + 2 = 30")
    for h in (2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 13, 14, 16, 18, 22, 25, 30, 46):
        k = 2 * max(h - 3, 0)
        print(f"  Coxeter number {h}: at most {float(FIXED + k * Q(5, 3)):.2f} forces ->", "impossible" if FIXED + k * Q(5, 3) < 30 else "possible by number")


def series():
    from core_least import Weil, whole
    from nosusy_e6_engine import Left, combine, vec
    L, V = Left("E6E6E6A2A2"), (0, 23, 37, 3, 15)
    v = vec(L, V)
    lab = lambda p, a: int(np.round(6 * (p @ v - a * (v @ v) / 2))) % 6      # noqa: E731
    pts = defaultdict(list)
    for a in range(6):
        for w, j in L.star:
            for k in range(40):
                p = combine(L, V, w, a, k / 18)[0]
                if len(p):
                    pts[a, j].append(p)
    step = {lab(p, 0): p for p in np.vstack(pts[0, 0])}
    reps = {(a, j, lab(p, a)): p for a in range(6) for j in range(3) for r in step.values() for p in [a * v + (pts[0, j][0][0] if j else 0) + r]}
    reps[0, 0, 0] = 0 * v
    assert len(reps) == 108
    K = sorted(reps)
    W, worst = Weil(np.array([reps[k] for k in K])), 0.
    for h in sorted({round(1 - round(x % 1, 6) % 1, 6) for x in W.q}):
        co, fit = W.coefficient(h), whole(W.q + h)
        for i in np.flatnonzero(fit):
            (a, j, f), E = K[i], round(-6 * h)
            if a == 0 and E == -6:
                if f == 0 and j == 0:
                    print("trace with nothing below zero", round(-co[i].real, 4), "= forces + 2")
                continue
            m, g = (a, f) if a < 4 else (6 - a, -f % 6)
            worst = max(worst, abs(-co[i].real - float(added(m, min(j, 1), E, g))))
    print("108 classes: largest distance from the exact values used in 'added':", worst)


def tally(D):
    out = {}
    for name in LISTS:
        T, B, F, bad, strict, u, zero = Counter(), Counter(), defaultdict(list), 0, 0, set(), []
        with open(D / f"{name}.z.l", "w") as z, open(D / f"{name}.one.l", "w") as one:
            for V, f, raw, bal, H in rows(D / f"{name}.out"):
                n, b = steps(raw), steps(bal)
                T[n] += 1
                B[b] += 1
                F[n].append(f)
                bad += forces(H) != f
                u.add(sum(k for q, k in H.items() if q[0] == 0))
                if n == 0:
                    s = not any(q[0] == 3 for q in H)
                    strict += s
                    zero.append({"V": V, "forces": f, "nothing with momentum either": s})
                if min(n, b) < 2:
                    print(*V, file=one if n and b else z)
        assert u == {COXETER[name] - 3}
        out[name] = {"list": LISTS[name], "shifts": sum(T.values()), "steps below zero": dict(sorted(T.items())), "in the balance": dict(sorted(B.items())), "forces": {k: [min(v), max(v)] for k, v in sorted(F.items())}, "sum rule fails": bad, "nothing below zero": len(zero), "nor with momentum": strict, "zero": zero}
        print({k: v for k, v in out[name].items() if k != "zero"}, flush=True)
    return out


def families(D, out):
    from sixth_lattices_tests import NAMES
    for name in list(LISTS)[1:]:
        want, rec = defaultdict(list), {}
        for k in ("z", "one"):
            for l in open(D / f"{name}.{k}.s"):
                a = [x.split() for x in l.split("|")]
                if len(a) > 9:
                    n = dict(zip(NAMES, map(int, a[5] + a[6] + a[7] + a[8]), strict=True))
                    want[tuple(map(int, a[0]))].append({"kY": float(a[4][0]), "free": int(a[4][1]) // 10, "cut": int(a[4][1]) % 10, **n})
        for V, f, raw, bal, _H in rows(D / f"{name}.out"):
            if V in want:
                rec[V] = f, steps(raw), steps(bal)
        G = defaultdict(list)
        for V, s in want.items():
            G[rec[V][1:]].append((min(x["kY"] for x in s), V, rec[V][0], any(x["kY"] < 1.667 and x["up"] for x in s), any(x["kY"] < 1.667 and x["up"] and not x["loose"] for x in s)))
        r = {f"n = {a}, balance {b}": {"shifts": len(g), "smallest k_Y": min(g)[0], "k_Y <= 5/3": sum(x[0] < 1.667 for x in g), "and first-order up": sum(x[3] for x in g), "and no loose fraction": sum(x[4] for x in g), "forces": [min(x[2] for x in g), max(x[2] for x in g)]} for (a, b), g in sorted(G.items())}
        out[name]["three families"] = r
        out[name]["three families, n = 0 or 1, by k_Y"] = [{"V": x[1], "k_Y": x[0], "forces": x[2], "n": k[0], "balance": k[1]} for k, g in sorted(G.items()) if k[0] < 2 for x in sorted(g)[:6]]
        two, single = set(), set()                                       # DIR/LIST.two.s: scan of the shifts with n = 2, KMAX 1.67, first-order up mass asked
        if (D / f"{name}.two.s").exists():
            for l in open(D / f"{name}.two.s"):
                a = [x.split() for x in l.split("|")]
                if len(a) > 9 and a[7][1] == "0":
                    two.add(tuple(a[0]))
                    if a[6][0] == "1":
                        single.add(tuple(a[0]))
            out[name]["n = 2, k_Y <= 5/3, first-order up, no loose fraction"] = {"shifts": len(two), "one heavy up": len(single)}
        print(LISTS[name], *(f"\n   {k}: {v}" for k, v in r.items()), "\n   n = 2, k_Y <= 5/3, first-order up, no loose fraction:", len(two), "one heavy up:", len(single))
        for x in out[name]["three families, n = 0 or 1, by k_Y"]:
            print("    ", x)


def best():
    from core_replace import depths
    from low_ky_orders import Light
    from m33_orders import Terms
    from sixth_lattices_forces import largest, misses
    from sixth_lattices_tests import study
    from sixth_susy_parity import parities
    d = json.loads((DATA / "core_depths.json").read_text())["best"]
    r = d["row"] | {"y": np.array(d["row"]["y"]), "V": BEST, "c": tuple(d["row"]["c"]), "w": tuple(d["row"]["w"])}
    print("depths of g, g^2, g^3 by core_replace.py:", [str(x) for x in depths("e6", BEST)])
    M, o = study("e6", r)
    a = M.at
    print({k: v for k, v in o.items() if k not in ("y", "V", "c", "w")})
    print("fields by power of the turn:", dict(sorted(Counter(M.K.tolist()).items())), {k: dict(Counter(M.K[a[k]].tolist())) for k in ("Q+", "u", "d", "~d", "e", "~e", "L-", "Hu-", "N")})
    print("Q: right charges", [np.round(M.h[i], 2).tolist() for i in a["Q+"]], "same left charge:", len({tuple(np.round(M.P[i], 4)) for i in a["Q+"]}) == 1)
    print("matter parities:", len(parities(M)[2]))
    print("largest log10 m_S where the forces meet, all extra masses free:", largest(o["kY"], o["pairs"]), "; miss at 3e3, 1e9, 1e10, 1e11, 5e11 GeV:", misses(o["kY"], o["pairs"]))
    T = Terms(Light(M), list(a["N"]), 4)
    for n, F in {"Q u H_u": ("Q+", "u", "Hu-"), "Q d H_d": ("Q-", "d", "L+"), "e L H_d": ("e", "L-", "L+"), "H_u with L or H_d": ("L-", "Hu+"), "Q L d": ("Q+", "L-", "d"), "u d d": ("u", "d", "d"), "u u d e": ("u", "u", "d", "e"), "Q Q Q L": ("Q+", "Q+", "Q-", "L-")}.items():
        c = Counter(T.least(x, singlet=True) for x in itertools.product(*[a[k] for k in F]))
        print("neutral values needed (up to 4):", n, {str(k): c[k] for k in sorted(c, key=str)}, flush=True)


if __name__ == "__main__":
    what = sys.argv[1]
    if what in ("tally", "families"):
        D, path = Path(sys.argv[2]), DATA / "core_depths.json"
        old = json.loads(path.read_text()) if path.exists() else {}
        if what == "tally":
            old["lists"] = tally(D)
        else:
            families(D, old["lists"])
            from sixth_lattices_tests import read
            r = next(x for x in read(D / "e6.z.s") if x["V"] == BEST and abs(x["kY"] - 7 / 3) < 1e-3)
            old["best"] = {"row": {k: v.tolist() if hasattr(v, "tolist") else v for k, v in r.items()}}
        path.write_text(json.dumps(old, separators=(",", ":")))
    else:
        globals()[what]()
