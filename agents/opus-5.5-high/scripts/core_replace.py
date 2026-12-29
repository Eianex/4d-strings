# ruff: noqa: E501, E741
r"""CORE-46: the balance of the strings with three families, and what can take the place of 'nothing turned below zero'  (report core-replace.md, R11600 to R11619)

balance : M30, M31, M43, M44, M36, M41, M42, M46, M47, M33 to M35, M51, M48, M49: lowest left energy that survives in each class, ways, space, zeros
stored  : the same for the 1164 stored strings of core_top_strings.json (right turn (1,1,2)/6, right side only) and the 441 of core_families_h.json
point   : a string whose operation turns only the right side and has nothing turned below zero (E8 x E8 x E6, turn (1,1,2)/6 of the left E6 written as a shift)
lattice : turns that keep one supercharge of each kind and that an integer matrix can do, by order, with det(1 - g); which orders leave only D = 4 if the right side turns alone
share   : for each order, sum of depths if every class gives 1/(its order), and the ceiling for the directions of space that follows

Left count: F = sum over L of exp(2 pi i p.V) q^(p^2/2 - 1).  Class g^k: L* + kV for k = 1, 2 and L + 3V for k = 3 (L* / L has order 3).
'Survives' = the sum of the phases of g over the states of that level is not zero, so that the level is seen in the ways of that class.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts CORE_DATA=<folder with the stored data> python core_replace.py [balance|stored|point|lattice|share]
"""
import itertools
import json
import os
import sys
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(os.environ.get("CORE_DATA", Path(__file__).resolve().parent.parent / "data"))
LAT = {"e6": "E6E6E6A2A2", "d4": "D4^5", "a4": "A4^5", "a5": "A5^4", "a2": "A2^11", "e8": "E8E8E6"}
WAYS = {1: 6, 2: 3, 3: 2}


def engine():
    import sixth_lattices_engine as S
    return S.E


@lru_cache(None)
def left(name):
    return engine().Left(LAT[name])


@lru_cache(None)
def piece(t, i, g, m):
    """{(norm, m-phase): number} of the component, norm < 2"""
    _, n, pv = engine().vectors(t, i, g, m)
    f = {1: 0, 2: 3, 3: 2}[m] * pv
    c = Counter(zip(np.round(n, 5).tolist(), (np.round(f, 5) % 1).round(5).tolist(), strict=True))
    return [(x, y, k) for (x, y), k in c.items() if x < 2 - 1e-4]


def levels(lat, V, m, words=None):
    """{left energy < 0: [states, |sum of phases|]} in the class g^m"""
    L = left(lat)
    out = {}
    for w, j in L.star:
        if m == 3 and j:
            continue
        cur = {(0., 0.): 1}
        for t, i, g in zip(L.types, V, w, strict=True):
            new = Counter()
            for (n, f), k in cur.items():
                for x, y, q in piece(t, i, g, m):
                    if n + x < 2 - 1e-4:
                        new[round(n + x, 5), round((f + y) % 1, 5)] += k * q
            cur = new
            if not cur:
                break
        for (n, f), k in cur.items():
            e = str(Q(n / 2 - 1).limit_denominator(18))
            assert abs(float(Q(e)) - n / 2 + 1) < 1e-4, (n, e)
            a = out.setdefault(e, [0, 0j])
            a[0] += k
            a[1] += k * np.exp(2j * np.pi * f)
    return {e: [k, round(float(abs(z)), 3)] for e, (k, z) in sorted(out.items(), key=lambda z: Q(z[0]))}


def depths(lat, V):
    """depth of the lowest surviving level, for g, g^2, g^3 (0: nothing below zero survives)"""
    out = []
    for m in (1, 2, 3):
        l = {e: z for e, (_, z) in levels(lat, V, m).items() if z > 1e-2}
        out.append(-min(map(Q, l), default=Q(0)))
    return tuple(out)


def total(d):
    return 1 + sum(WAYS[m] * x for m, x in zip((1, 2, 3), d, strict=True))


def rows441():
    """depths of the 441 from the stored lowest energies"""
    out = []
    for r in json.loads((DATA / "core_families_h.json").read_text()):
        out.append((tuple(Q(-r["left vacuum"][k]).limit_denominator(6) for k in "123"), r))
    return out


def strings():
    return json.loads((DATA / "core_top_strings.json").read_text())


def balance():
    print("sum of depths = 1 (unturned) + 6 x depth(g) + 3 x depth(g^2) + 2 x depth(g^3); space = 2 x 12/24 = 1; zeros = sum - 1")
    seen = set()
    for r in strings():
        if r["name"] and r["name"] not in seen:
            seen.add(r["name"])
            d = depths(r["lattice"], r["V"])
            print(f"  {r['name']} ({LAT[r['lattice']]}, V = {tuple(r['V'])}, k_Y {r['kY']:.4f}): depths {[str(x) for x in d]}, parts 1 + {' + '.join(str(WAYS[m] * x) for m, x in zip((1, 2, 3), d, strict=True))} = {total(d)}, zeros {total(d) - 1}")
            if r["name"] in ("M30", "M43"):
                for m in (1, 2, 3):
                    print(f"      g^{m}: left energy: [states, |sum of phases|]", levels(r["lattice"], r["V"], m))
    from core_families_h import e6_elements
    from core_families_model import CHOICE
    from core_families_states import build
    X = {k[2]: k for k in e6_elements()}
    row = json.loads((DATA / "core_families_h.json").read_text())[271]
    for name, (k1, k2, x, t, *_) in (("M48", CHOICE["two and one"]), ("M49", CHOICE["two copies"]), ("M51", (*map(tuple, row["h"][:2]), row["h"][2][2], row["t"]))):
        S = build(k1, k2, X[x], t)
        d, show = [], []
        for m in (1, 2, 3):
            c = {}
            for j in range(3) if m < 3 else (0,):
                p = S.points(m, j, 2, exact=False)
                e, f = (p * p).sum(1) / 2 - 1, {1: 0, 2: 3, 3: 2}[m] * (p @ S.v)
                for a, b in zip(e, f, strict=True):
                    if a < -1e-5:
                        k = str(Q(a).limit_denominator(18))
                        c.setdefault(k, [0, 0j])
                        c[k][0] += 1
                        c[k][1] += np.exp(2j * np.pi * b)
            c = {k: [n, round(float(abs(z)), 3)] for k, (n, z) in sorted(c.items(), key=lambda z: Q(z[0]))}
            show.append(c)
            d.append(-min((Q(k) for k, (_, z) in c.items() if z > 1e-2), default=Q(0)))
        print(f"  {name}: depths {[str(x) for x in d]}, parts 1 + {' + '.join(str(WAYS[m] * x) for m, x in zip((1, 2, 3), d, strict=True))} = {total(d)}, zeros {total(d) - 1}; levels {show}")


def stored():
    T, best = Counter(), {}
    seen = {}
    for r in strings():
        k = r["lattice"], tuple(r["V"])
        if k not in seen:
            seen[k] = depths(*k), r["kY"]
    for (lat, _), (d, _k) in seen.items():
        T[d] += 1
        best[lat] = min(best.get(lat, 99), total(d))
    print(f"different shifts among the {len(strings())} stored rows with three families: {len(seen)}; smallest sum of depths by lattice {({k: str(v) for k, v in best.items()})}")
    print("depths (g, g^2, g^3) | quanta below zero (6 x, 3 x, 2 x) | sum of depths: number of shifts")
    for d, n in sorted(T.items(), key=lambda z: (total(z[0]), z[0])):
        print("  ", [str(x) for x in d], [str(WAYS[m] * x) for m, x in zip((1, 2, 3), d, strict=True)], str(total(d)), ":", n)
    share = (Q(1, 6), Q(1, 3), Q(1, 2))
    print("obey 'nothing turned below zero':", T[Q(0), Q(0), Q(0)], "; every class gives exactly 1/(its order):", T[share])
    for (lat, V), (d, k) in seen.items():
        if total(d) == 2:
            print("   sum 2:", LAT[lat], V, "k_Y", k)
    print("smallest sum by k_Y (up to 5/3):", {k: str(min(total(d) for d, x in seen.values() if round(x, 3) == k)) for k in sorted({round(x, 3) for _, x in seen.values()}) if k < 1.67})
    three = json.loads((DATA / "core_families_three.json").read_text())
    keys = {(json.dumps(r["h"]), r["t"]) for r in three}
    F = Counter(d for d, r in rows441() if (json.dumps(r["h"]), r["t"]) in keys)
    print("the 57 rows with three families of the 441 (stored lowest energies, survival not tested):", {str([str(x) for x in d]): n for d, n in sorted(F.items(), key=lambda z: total(z[0]))})


def point():
    E = engine()
    lab6, lab8 = E.comp("E6")[4], E.comp("E8")[4]
    r6 = E.comp("E6")[0]
    # the turn (1,1,2)/6 of the E6 lattice acts on the 72 roots without fixing any: trace on the 78 = sum of its eigenvalues on the 6 coordinates
    a = np.array([1, 1, 2]) / 6
    want = [2 * np.cos(2 * np.pi * k * a).sum() for k in (1, 2)]
    ok = [i for i, (_, V, _g) in enumerate(lab6) if all(abs(6 + np.cos(2 * np.pi * k * (r6 @ V)).sum() - w) < 1e-6 for k, w in zip((1, 2), want, strict=True))]
    print("shifts of E6 with the traces of the turn (1,1,2)/6 for g and g^2 (g^3 keeps roots of the still plane):", [lab6[i][0] for i in ok], "norms", [round(float(lab6[i][1] @ lab6[i][1]), 4) for i in ok], "class of 6 V", [lab6[i][2] for i in ok])
    out = Counter()
    ex = {}
    for i6 in ok:
        for i, j in itertools.combinations_with_replacement(range(len(lab8)), 2):
            V = (i, j, i6)
            V2 = sum(float(x @ x) for x in (lab8[i][1], lab8[j][1], lab6[i6][1]))
            if abs(3 * V2 - round(3 * V2)) > 1e-6:                         # levels: V^2 in Z/3
                continue
            d = depths("e8", V)
            assert all((WAYS[m] * x).denominator == 1 for m, x in zip((1, 2, 3), d, strict=True))
            f = forces("e8", V)
            out[tuple(map(str, d)), f] += 1
            ex.setdefault(tuple(map(str, d)), (V, [lab8[i][0], lab8[j][0], lab6[i6][0]]))
    for k, n in sorted(out.items(), key=lambda z: z[0][1]):
        print("   depths", *k[0], "| forces at the E6 point", k[1], "| pairs", n)
    z = ("0", "0", "0")
    if z in ex:
        V, lab = ex[z]
        print("nothing turned below zero, example V =", V, "Kac labels", lab)
        for m in (1, 2, 3):
            print("    class", m, "levels below zero", levels("e8", V, m))


def forces(lat, V):
    E, L = engine(), left(lat)
    x = E.vec(L, V)
    n = 22
    for w in L.words:                                                      # roots of L: vectors of norm 2 with whole product with V
        p, pv = E.combine(L, V, w, 0)
        n += int((np.abs(pv - np.round(pv)) < 1e-5).sum())
    assert len(x)
    return n


def lattice():
    """turns (0, a, b, a + b) of order n (one charge of each kind) that an integer matrix can do: eigenvalues closed under all units modulo n"""
    from math import gcd
    print("order n | possible with two still planes (D = 6), det(1 - g) | possible with one still plane (D = 4), det(1 - g); turns up to exchange and sign")
    for n in range(2, 31):
        res = {2: {}, 1: {}}
        for a in range(n):
            for b in range(a, n):
                t = [x % n for x in (a, b, -a - b)]
                g = [x for x in t if x]
                if len(g) < 2 or gcd(gcd(*g), n) != 1:
                    continue
                ev = Counter([*g, *[n - x for x in g]])
                if any(Counter({k * u % n: m for k, m in ev.items()}) != ev for u in range(1, n) if gcd(u, n) == 1):
                    continue
                det = round(float(np.prod([4 * np.sin(np.pi * x / n)**2 for x in g])), 6)
                res[4 - len(g)][min(tuple(sorted(x * u % n for x in t)) for u in range(1, n) if gcd(u, n) == 1)] = int(det)
        if res[2] or res[1]:
            print(f"   {n} | {res[2] or '-'} | {res[1] or '-'}")
    print("   right side alone: |N*/N| divides det(1 - g); det 1 asks for an even unimodular lattice of rank 4, which does not exist: order 6 loses D = 6")


def share():
    def ways(n):
        out = Q(n)
        for p in range(2, n + 1):
            if n % p == 0 and all(p % d for d in range(2, p)):
                out *= 1 + Q(1, p)
        return int(out)
    print("order | ways | sum of depths if nothing turned is below zero | if every class gives 1/(its order), classes by gcd, squarefree orders | ceiling of directions in both cases")
    for n in (1, 2, 3, 6):
        k = sum(n % d == 0 for d in range(1, n + 1))
        print(f"   {n} | {ways(n)} | 1 | {k} | {Q(24, ways(n))} and {Q(24 * k, ways(n))}")


if __name__ == "__main__":
    for f in sys.argv[1:] or ["balance", "stored", "point", "lattice", "share"]:
        print("==", f, flush=True)
        globals()[f]()
