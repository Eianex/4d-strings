# ruff: noqa: E501, E731
"""core-origin31: the two "3 + 1", planes of the right side and colours with the lepton  (report core-origin31.md, R14020 to R14039)

axes    : inside SO(8), a SU(3) of three planes and the three SU(4) that contain it; what the fourth direction of each is
entries : right-hand entry (hand, inner charge q) of every massless fermion, all sectors of the nine turns that keep one supercharge and turn three planes
strings : the same for the stored fields of M1 (core_steps1.json and the labels of m1-joint), by kind of particle
bosons  : the map from the two directions of space to SO(10) x E8 at level one, exact, and what the sign of space becomes
energy  : exact identities of the brief, true or false
quarter : (floats, tolerance 1e-6) the 23 stored strings of order four with three Q (nosusy_quarter.json), rebuilt with one supercharge (h left out) and as stored (h without supersymmetry)
Exact fractions, one second, except quarter.   Run: LABELS=/tmp/m1-joint/L.pkl python core_origin31.py [part ...]
"""
import itertools
import json
import os
import pickle
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path

H, DATA = Q(1, 2), Path(__file__).resolve().parents[1] / "data"
TURNS = {"(1,1,-2)/3": (1, 1, -2, 3), "(1,1,-2)/4": (1, 1, -2, 4), "(1,1,-2)/6": (1, 1, -2, 6), "(1,2,-3)/6": (1, 2, -3, 6), "(1,2,-3)/7": (1, 2, -3, 7),
         "(1,2,-3)/8": (1, 2, -3, 8), "(1,3,-4)/8": (1, 3, -4, 8), "(1,4,-5)/12": (1, 4, -5, 12), "(1,5,-6)/12": (1, 5, -6, 12)}
dot = lambda a, b: sum((x * y for x, y in zip(a, b, strict=True)), Q(0))


def axes():
    roots = [tuple(Q(v) for v in r) for r in itertools.product((-1, 0, 1), repeat=4) if dot(r, r) == 2]
    a2 = [r for r in roots if r[0] == 0 and sum(r) == 0]
    spin = [s for s in itertools.product((H, -H), repeat=4)]
    print("plane 0 = space, planes 1, 2, 3 = inner; SU(3) of the inner planes has", len(a2), "roots")
    for name, ax in (("space sign", (1, 0, 0, 0)), ("supercharge that stays", (H,) * 4), ("spinor of the other kind", (-H, H, H, H))):
        a3 = [r for r in roots if dot(r, ax) == 0]
        assert set(a2) <= set(a3) and len(a3) == 12
        out = {}
        for rep, ws in (("vector", [tuple(Q(s * (i == j)) for j in range(4)) for i in range(4) for s in (1, -1)]), ("spinor +", [s for s in spin if s.count(-H) % 2 == 0]), ("spinor -", [s for s in spin if s.count(-H) % 2])):
            c = Counter(str(dot(w, ax)) for w in ws)
            out[rep] = dict(c)
        print(f"  SU(4) with {len(a3)} roots, fourth direction = {name}: charge along it", out)
    print("  third inner number q = s1 + s2 + s3 of the 4 with hand +1/2:", sorted(str(sum(s[1:])) for s in spin if s[0] == H and s.count(-H) % 2 == 0), "= 3 x (-1/2) and 1 x (+3/2); B - L of (quark x 3, lepton) = 1/3, -1: q = -3/2 (B - L)")


def massless(t):
    """{sector: Counter of (hand, q)} for massless right-moving fermions, vibrations of the turned planes included"""
    n, out = t[3], {}
    for k in range(n):
        kv = [Q(0), *(Q(k * a, n) for a in t[:3])]
        eta = [x % 1 for x in kv]
        zero, steps = sum(e * (1 - e) for e in eta) / 2, sorted({s for e in eta if e for s in (e, 1 - e)})
        have = {Q(0)}
        for _ in range(12):
            have |= {a + s for a in have for s in steps if a + s <= H}
        c = Counter()
        near = [[x for m in range(-3, 4) if abs(x := m + H + a) <= 1] for a in kv]
        for w in itertools.product(*near):
            if sum(w) % 2 == 0 and H - dot(w, w) / 2 - zero in have:                    # sum of the turn is 0, so the class of the spinor is read on the sum
                c[str(w[0]), str(sum(w[1:]))] += 1
        out[k] = c
    return out


def entries():
    for name, t in TURNS.items():
        z = massless(t)
        still = [k for k in z if all(k * a % t[3] == 0 for a in t[:3])]
        one = [k for k, c in z.items() if any(abs(Q(q)) == Q(3, 2) for _, q in c)]
        turned = Counter()
        for k, c in z.items():
            if k not in still:
                turned += Counter({e: 1 for e in c})
        assert one == still and all((Q(h), Q(q)) in {(H, -H), (-H, H)} for h, q in turned)
        print(f"  {name:12} unturned {dict(z[0])} | turned sectors with massless fermions {sum(bool(c) for k, c in z.items() if k not in still)} of {t[3] - 1}: only {sorted(turned)}")


def strings():
    f = json.loads((DATA / "core_steps1.json").read_text())["fields"]
    print("M1, fields of our matter by kind: q of the boson in units of the turn", {k: dict(Counter(str(Q(sum(a["r"]), 6)) for a in v)) for k, v in f.items()})
    by = defaultdict(Counter)
    for k, v in f.items():
        for a in v:
            if a["class"] == [0, 0]:
                by[k][next(i + 1 for i in range(3) if a["r"][i])] += 1
    print("M1, unturned matter: which inner plane it uses (space would be 0)", {k: dict(c) for k, c in by.items()})
    if "LABELS" in os.environ:
        m = pickle.loads(Path(os.environ["LABELS"]).read_bytes())["mult"]
        print("M1, all", len(m), "multiplets, neutral and extra ones included:", dict(Counter(str(Q(int(sum(a["rB"])), 6)) for a in m)))


def bosons():
    def data(n):
        i = {1: -1j, 3: 1j}[n % 4]
        S = [[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, i, -i], [1, -1, -i, i]]                  # twice S, classes 0, v, s, c
        return S, [Q(0), H, Q(n, 8), Q(n, 8)]
    (S1, h1), (S5, h5) = data(1), data(5)
    p, g = [1, 0, 2, 3], [1, 1, -1, -1]                                                    # exchange 0 and v, minus sign on the spinors
    assert all(g[a] * g[b] * S5[p[a]][p[b]] == S1[a][b] for a in range(4) for b in range(4))
    assert all((h5[p[a]] - Q(5 + 8, 24) - h1[a] + Q(1, 24)).denominator == 1 for a in range(4))
    print("SO(2) and SO(10) x E8, level one: same S and T after 0 <-> v and a minus sign on the spinors: True")
    c = Counter()
    for w in itertools.product((1, -1), repeat=5):
        col, weak = w[0] * w[1] * w[2], w[3] * w[4]
        c[("16" if col * weak == 1 else "16bar"), "B-L " + str(Q(sum(w[:3]), 3)), "doublet" if weak == -1 else "singlet"] += 1
    print("sign of space = product of the five signs (3 of colour, 2 of the weak force); states of each hand:")
    for k in sorted(c):
        print("  ", *k, c[k])


def quarter():
    import numpy as np
    from nosusy_quarter import S, U
    from nosusy_quarter_fall import build
    from origin22_half import Model, factors
    J, all_p, all_h, sets, hand = np.array([1, 1, -1]), Counter(), Counter(), Counter(), defaultdict(lambda: np.zeros(2, dtype=int))
    for r in json.loads((DATA / "nosusy_quarter.json").read_text())["three Q"]:
        M = build(r)
        L = M.left
        v, d = M.sh[0][0], M.sh[1][0]
        assert np.allclose(M.sh[0][1], U) and np.allclose(M.sh[0][2], S) and np.allclose(M.sh[1][0], d)
        P = Model(L, [(v, U, S), *M.sh[2:]], [4] + [2] * (len(M.sh) - 2))
        for tag, X, tot in (("one supercharge", P, all_p), ("stored", M, all_h)):
            F, V = [], []
            for a, st in X.light().items():
                for w, _u, x, b, el, er, _ in st:
                    if abs(er) > 1e-6 or el < -.5:
                        continue
                    if b and abs(x[0]) > .5:
                        V.append(w)
                    elif not b and x[0] > 0:
                        F.append((a[0] % 4 == 0, w, round(2 * float(x[1:] @ J))))
            V = np.unique(np.round(np.array(V), 6), axis=0)
            W, q, still = np.array([f[1] for f in F]), np.array([f[2] for f in F]), np.array([f[0] for f in F])
            adj = np.array([(np.abs(V - w).max(1) < 1e-4).any() or np.abs(w).max() < 1e-4 for w in W])
            fac, kinds = factors(V), np.zeros(len(F), dtype=bool)
            for i, (n, c) in enumerate(fac):
                for j, (m, e) in enumerate(fac):
                    if n == "A2" and m == "A1" and i != j:                                  # the triplet and doublet of the stored three Q
                        t, u = np.round(W @ c.T).astype(int), np.round(W @ e[0]).astype(int)
                        x, y = (t == [1, 0]).all(1) & (u == 1), (t == [0, 1]).all(1) & (u == 1)
                        if abs(int(x.sum()) - int(y.sum())) == 3:
                            kinds |= x | y
            for size in (1, 3):                                                             # hand: charges w present with -w missing, by |q|
                z = Counter(tuple(int(t) for t in np.round(w * 1e4)) for w in W[(np.abs(q) == size) & ~adj])
                hand[tag, f"|q| = {size}/2"] += np.array([sum(z.values()), sum(abs(n - z[tuple(-t for t in w)]) for w, n in z.items()) // 2])
            for x, k, ad, s in zip(q, kinds, adj, still, strict=True):
                tot[f"q {Q(int(x), 2)}", "unturned" if s else "turned", "charge of a force" if ad else "matter"] += 1
                if k and not ad:
                    sets[tag, f"q {Q(int(x), 2)}", "Q of a set with net three, " + ("unturned" if s else "turned")] += 1
    print("fermions of hand +1/2, 23 strings together")
    for t, c in (("one supercharge", all_p), ("as stored, no supersymmetry", all_h)):
        print(" ", t)
        for k in sorted(c):
            print("    ", *k, c[k])
    for k in sorted(sets):
        print("  ", *k, sets[k])
    print("matter by size of q: fields, and fields without a partner of opposite charge and the same hand")
    for k in sorted(hand):
        print("  ", *k, *hand[k])


def energy():
    e = lambda t: -Q(1, 8) + t / 2
    print("start of a plane with turn t: -1/8 + t/2; space, inner sum, inner / space, total")
    for name, t in TURNS.items():
        a = [min(Q(x, t[3]) % 1, 1 - Q(x, t[3]) % 1) for x in t[:3]]
        s = sum(e(x) for x in a)
        print(f"  {name:12} {e(Q(0))} {s} {s / e(Q(0))} {s + e(Q(0))}", "<- equal" if s == e(Q(0)) else "<- opposite" if s == -e(Q(0)) else "")
    print("one sign costs 1/8: space 1/8 + three inner 3/8 =", Q(1, 8) + Q(3, 8), "(supercharge); three colour signs 3/8 + two weak signs 2/8 =", Q(3, 8) + Q(2, 8), "(family)")
    print("part along the fourth direction, q^2/6: single entry", Q(3, 2)**2 / 6, "| triple entry", H**2 / 6, "+ SU(3)", Q(1, 3), "=", H**2 / 6 + Q(1, 3))
    print("2^(n-1) = n + 1 (half of the spinor of n planes against n + 1):", {n: (2**(n - 1), n + 1) for n in range(1, 6)})


if __name__ == "__main__":
    every = (axes, entries, strings, bosons, energy, quarter)
    for part in [p for p in every if p.__name__ in sys.argv[1:]] or every:
        print("==", part.__name__)
        part()
