# ruff: noqa: E501
"""CORE-11: what is left of the law 26 -> 10 -> 4 without spacetime supersymmetry (report core-nosusy.md, R10900 to R10919).

  fermion  right side of a massless fermion: Ramond energy per plane, inner weight (10 - D)/16, part paid by the common charge q
  turns    all turns of a rank-6 lattice with no fixed vector, supersymmetry NOT asked: the lowest vacuum among right-only turns that have a lattice
  sectors  NS vacuum and first modes of every power of the turns of M27 and of model 610
  s610     stored massless states of model 610: helicity against q, scalars, three families by half, tree Yukawas by q of the Higgs
  m27      the same for M27 (spectrum rebuilt from the stored shifts)
  astra    check of Astra's input of 29 Dec (vacuum -1/6 assumed; order of the spinor lift; units of step 3 for every D >= 4)
  balance  Astra's R2454, preliminary form: the first positive NS fermion mode pays the vacuum, half turns included; which turns allow a massless turned scalar
  higgs    vector order 6, three turned planes: which turns let power k of the generator hold a massless scalar, and what pays its vacuum
  cache    helicity against q in the pickled spectra of orbit 5 (argument: path of full.pkl, not in the repository)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_nosusy.py fermion | turns | sectors | s610 | m27 | astra | balance | higgs | cache FILE
q = r1 + r2 + r3 (inner H-momentum); a state of common charge q spends q^2/(2m) of its weight there, m inner planes.
"""
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import prod
from pathlib import Path

import numpy as np

H, DATA = F(1, 2), Path(__file__).resolve().parents[1] / "data"


def boson(t):
    """Vacuum of the two bosons of a plane turned by t."""
    return -F(1, 12) + t * (1 - t) / 2


def ns(t):
    t = min(t % 1, 1 - t % 1)
    return -F(1, 8) + t / 2


def fermion():
    for t in {F(k, n) for n in range(1, 25) for k in range(n)}:
        assert boson(t) + (-boson(t)) == 0                                # periodic partners have the modes of the bosons, with the other sign
        f = min(t, 1 - t)
        assert boson(H - f) == -(ns(t) - boson(t)) and ns(t) == boson(t) - boson(H - f)     # NS partners: bosons displaced half a turn
        # same plane bosonised: spin weight x^2/2 of the ground state, x = 1/2 - t, over -1/24 (one boson) and the two bosons
        x = H - t
        assert t in (0, H) or boson(t) + x * x / 2 - F(1, 24) == 0
    print("Ramond: every plane, whatever its turn, has energy 0. No number of directions follows.")
    for m in range(5):
        n = 8 - 2 * m
        print(f"D = {n + 2}: spin weight of space {F(n, 16)}, inner weight of a massless fermion {F(m, 8)}, sum {F(n, 16) + F(m, 8)}")
        assert F(n, 16) + F(m, 8) == H
    print("inner planes m, charges q of the periodic ground states (steps of 1), part of the weight in the common charge q^2/(2m), in 1/24:")
    for m in range(1, 5):
        qs = [F(m, 2) - k for k in range(m + 1)]
        print("  ", m, [(str(q), str(24 * q * q / (2 * m))) for q in qs], " matter q = m/2 - 1:", F(m, 2) - 1)
    pays = [m for m in range(1, 200) if (F(m, 2) - 1)**2 / (2 * m) == F(1, 24)]
    assert pays == [3] and all(3 * (m - 2)**2 - m == (3 * m - 4) * (m - 3) for m in range(9))
    print("matter pays exactly the vacuum -1/24 of the common charge only for m =", pays)
    # turned ground states: q = sum of (1/2 - t); half-odd exactly if the sum of the turns is whole
    for t in combinations_with_replacement([F(k, 12) for k in range(1, 12)], 3):
        q = sum(H - x for x in t)
        assert ((2 * q) % 2 == 1) == (sum(t).denominator == 1)
        assert abs(q) < F(3, 2) and ((q * q / 6 == F(1, 24)) == (sum(t).denominator == 1))
    print("turned sectors: the common charge is +-1/2 (weight 1/24) if and only if the sum of the three turns is whole; (1/6,1/6,1/6) gives", F(1, 1), "and (1/2,1/2,1/2) gives 0")
    # tree Yukawa: q1 + q2 + qH = 0, and qH^2/6 <= 1/2 for a massless scalar
    c = defaultdict(set)
    for a, b in product([F(k, 2) for k in (-3, -1, 1, 3)], repeat=2):
        q = -(a + b)
        if q * q / 6 <= H:
            same = (a - b) % 2 == 0                                       # same half: -1/2 and 3/2, or 1/2 and -3/2
            c[same].add(abs(q))
    assert c == {True: {1}, False: {0}}
    print("Higgs of two fermions of the same half: |q| = 1, cost 1/6; of different halves: q = 0, cost 0")
    assert F(1, 6) / (F(1, 24) + F(1, 48) + F(1, 48)) == 2


def turns():
    from core_left import at_one, lattice_turns
    rows = []
    for t, c in lattice_turns().items():
        whole = any((a * t[0] + b * t[1] + t[2]).denominator == 1 for a in (1, -1) for b in (1, -1))
        rows.append((sum(map(ns, t)) + ns(F(0)), prod(map(at_one, c)), t, c, whole))
    rows.sort()
    # R even, positive, rank 6, g trivial on R*/R: |R*/R| divides det(1 - g).  1, 2, 5: excluded by the signature mod 8 (Milgram). 4: R = D6, g a signed permutation
    signature = {1: {0}, 2: {1, 7}, 5: {0, 4}}                            # signatures mod 8 of the even lattices with that number of classes
    assert all(6 not in s for s in signature.values())
    d6 = set()                                                            # characteristic polynomials (as orders) of signed permutations of 6 with no fixed vector: all cycles negative
    for n in range(1, 7):
        for ls in combinations_with_replacement(range(1, 7), n):
            if sum(ls) == 6:
                d6.add(tuple(sorted(o for k in ls for o in range(1, 2 * k + 1) if 2 * k % o == 0 and k % o)))
    print(len(rows), "turns with one still plane, supersymmetry not asked;", sum(r[4] for r in rows), "with whole sum")
    alive = []
    for v, det, t, c, whole in rows:
        ds = [d for d in range(1, det + 1) if det % d == 0 and 6 in signature.get(d, {6})]
        ok = bool(ds) and not (ds == [4] and tuple(sorted(c)) not in d6)
        if v <= F(-1, 8):
            print(f"  vacuum {v!s:>6}  turn {', '.join(map(str, t)):>18}  det {det}  {'whole sum' if whole else '':9}  right-only: {'not excluded' if ok else 'no lattice'}")
        if ok:
            alive.append((v, t))
    assert alive[0] == (F(-1, 6), (F(1, 6), F(1, 6), F(1, 3))) and alive[1][0] > F(-1, 6) and rows[0][2] == (F(1, 6),) * 3
    print("lowest right-only turn:", *alive[0][1], " next vacuum not excluded:", alive[1][0])


def sectors():
    for name, t in (("M27", (F(1, 6), F(1, 6), F(1, 3))), ("610", (F(1, 6), F(1, 3), H))):
        for k in range(4):
            s = [min(k * x % 1, 1 - k * x % 1) for x in t]
            print(name, "power", k, "turns", *s, " NS vacuum", ns(F(0)) + sum(map(ns, s)), " first boson mode", min([x for x in s if x] or [1]), " first fermion mode", H - max(s), " Ramond 0")


def show(name, fer, sca):
    """fer: (half, q of the left-handed state), sca: (half, q), with multiplicity."""
    print(name, "left-handed fermions (half, q):", dict(sorted((f"{b} {q:+.1f}", n) for (b, q), n in fer.items())), " scalars:", dict(sorted((f"{b} {q:+.0f}", n) for (b, q), n in sca.items())))
    assert {k for k in fer} <= {(0, -.5), (0, 1.5), (1, .5), (1, -1.5)} and {(b, abs(q)) for b, q in sca} <= {(0, 1), (1, 0)}


def s610():
    import e6_no_susy_yukawa as y
    d = json.loads(y.DATA.read_text())
    gi = np.array(json.loads((DATA / "e6_no_susy_orbits.json").read_text())["ginv"])
    m = y.Model(d["rows"], gi, [np.array(c) for c in d["colour"]], np.array(d["weak"]))
    for X in (m.F, m.S):
        for f in X:
            f["c"] = round(float(sum(f["L"][-3:])) / y.DEN, 3) + 0.
    fer, sca = Counter(), Counter()
    for f in m.F:
        fer[f["al"], f["c"]] += f["n"]
    for f in m.S:
        sca[f["al"], f["c"]] += f["n"]
    show("610", fer, sca)
    net, pw = {}, defaultdict(Counter)
    for n, (c, t, h) in {"Q": ((1, 0), 1, 1), "uc": ((-1, 0), 0, -4), "dc": ((-1, 0), 0, 2), "L": ((0, 0), 1, -3), "ec": ((0, 0), 0, 6)}.items():
        x = Counter()
        for s in (1, -1):
            for i in m.pick(m.F, tuple(s * z for z in c), t, s * h):
                x[m.F[i]["al"]] += s * m.F[i]["n"]
                pw[n][m.F[i]["a"], m.F[i]["al"]] += s * m.F[i]["n"]
        net[n] = (x[0], x[1])
    print("net number (even half, odd half):", net)
    assert set(net.values()) == {(0, 3)}
    print("net number by (power, half):", {k: {z: v for z, v in sorted(x.items()) if v} for k, x in pw.items()})
    free = (0, 0)
    for n, A, B in (("up", m.pick(m.F, (1, 0), 1, 1), m.pick(m.F, (-1, 0), 0, -4)), ("down", m.pick(m.F, (1, 0), 1, 1), m.pick(m.F, (-1, 0), 0, 2)), ("electron", m.pick(m.F, free, 1, -3), m.pick(m.F, free, 0, 6))):
        k = Counter((m.F[i]["al"], m.F[j]["al"], abs(m.S[s]["c"])) for i in A for j in B for s in m.cubic(m.F[i], m.F[j]) if m.S[s]["col"] == free)
        print(f"  tree Yukawas allowed, {n}: (half, half, |q| of the Higgs):", {f"{a}{b} {q:.0f}": v for (a, b, q), v in sorted(k.items())})


def m27():
    from nosusy_e6_scan import orient
    from origin22_half import factors
    from turn_theorem_sixh import Six
    d = json.loads((DATA / "nosusy_sixth.json").read_text())
    at = [14, 76, 94, 1]
    r = next(x for x in d["shifts"] if x["i"] == at)
    sol = next(x for x in d["three complete families without odd scalar"] if x["i"] == at)["sols"][0]
    M = Six([np.array(x) for x in r["v"]], [np.array(x) for x in r["u"]])
    fer, sca, vec = [], [], []
    for a, b in product(range(6), range(2)):
        for p, k, x, bos, en in M.states(a, b):
            assert en > -1e-6
            if en > 1e-6 or not p.any():
                continue
            s = (a, b, p, np.r_[k, x[1:]], round(float(sum(x[1:])), 3) + 0.)
            if not bos and x[0] > 0:
                fer.append(s)
            elif bos and abs(x[0]) < .4:
                sca.append(s)
            elif bos:
                vec.append(p)
    show("M27", Counter((s[1], s[4]) for s in fer), Counter((s[1], s[4]) for s in sca))
    fac = factors(np.unique(np.round(np.array(vec), 6), axis=0))
    P = np.array([s[2] for s in fer])
    w = fac[sol["w"]][1]
    c, n = orient(P, fac[sol["c"]][1], w)
    Y = np.array(sol["Y"][0]["vector"])

    def label(p):
        return tuple(np.round(c @ p).astype(int).tolist()), round(float(w[0] @ p)), round(6 * float(Y @ p))
    lab = [label(p) for p in P]
    sg = 1 if sum(x == ((1, 0), 1, 1) for x in lab) - sum(x == ((-1, 0), 1, -1) for x in lab) == 3 else -1
    names = {"Q": ((1, 0), 1, 1), "uc": ((-1, 0), 0, -4), "dc": ((-1, 0), 0, 2), "L": ((0, 0), 1, -3), "ec": ((0, 0), 0, 6)}
    net, ix, pw = {}, {}, defaultdict(Counter)
    for k, (a, b, h) in names.items():
        x = Counter()
        ix[k] = [i for i, z in enumerate(lab) if z == (a, b, sg * h)]
        for i, z in enumerate(lab):
            s = (z == (a, b, sg * h)) - (z == ((-a[0], a[1]), b, -sg * h))
            x[fer[i][1]] += s
            pw[k][fer[i][0]] += s
        net[k] = (x[0], x[1])
    print("net", n, "number (even half, odd half):", net)
    assert set(net.values()) == {(3, 0)}
    print("net number by power:", {k: {z: v for z, v in sorted(x.items()) if v} for k, x in pw.items()})
    pos = defaultdict(list)
    for s in sca:
        pos[s[1], *np.round(np.r_[s[2], s[3]], 3) + 0.].append(s)
    for A, B in (("Q", "uc"), ("Q", "dc"), ("L", "ec")):
        k, z = Counter(), Counter()
        for i, j in product(ix[A], ix[B]):
            f, g = fer[i], fer[j]
            for s in pos.get(((f[1] + g[1]) % 2, *np.round(-np.r_[f[2] + g[2], f[3] + g[3]], 3) + 0.), ()):
                if (s[0] + f[0] + g[0]) % 6 == 0:
                    k[f[1], g[1], abs(s[4])] += 1
                    z[f[0], g[0], s[0]] += 1
        print("  tree Yukawas allowed", A, B, "(half, half, |q| of the Higgs):", dict(k), " powers (fermion, fermion, Higgs):", dict(z))


def astra():
    sums = {}
    for t in combinations_with_replacement(range(4), 4):                  # four planes, sixths, orders dividing 6, half turns allowed
        v = sum(ns(F(k, 6)) for k in t)
        assert v == -H + F(sum(t), 12)
        still = t.count(0)
        n = int(np.lcm.reduce([F(k, 6).denominator for k in t]))
        whole = any(sum(s * k for s, k in zip(e, t, strict=True)) % 6 == 0 for e in product((1, -1), repeat=4))
        sums[t] = (v, still, n, sum(t) % 2 == 0, whole)                   # sixth power on every spinor weight: (-1)^(sum of sixths), for either sign of the lift
    six = {t: z for t, z in sums.items() if z[0] == F(-1, 6)}
    print("vacuum -1/6, order dividing 6:", {t: f"{z[1]} still, order {z[2]}" for t, z in six.items()})
    assert max(z[1] for z in six.values()) == 2 and [t for t, z in six.items() if z[1] == 1] == [(0, 1, 1, 2)]
    lift = {t: z for t, z in sums.items() if z[2] == 6 and z[3]}
    print("vector order 6 and spinor order 6, by still planes:", {k: [t for t, z in lift.items() if z[1] == k] for k in range(4)})
    assert not [t for t, z in lift.items() if z[1] == 3]
    print("  with one still plane and no whole sum:", [t for t, z in lift.items() if z[1] == 1 and not z[4]])
    for d in (4, 6, 8, 10):
        c = F(3 * (10 - d), 2)
        print(f"D = {d}: inner units on a side with partners {c}, needed 10")
        assert c <= 9


def balance():
    seen, half = Counter(), []
    for n in (24, 30, 42):
        for k in combinations_with_replacement(range(n // 2 + 1), 4):
            t = [F(x, n) for x in k]
            if not any(t):
                continue
            vac, top, turned = -H + sum(t) / 2, max(t), sum(x > 0 for x in t)
            modes = [y for x in t for y in (H - x, H + x) if y > 0]       # positive fermion modes of the eight real partners (two of each)
            pays = vac == -min(modes)
            if top < H:
                assert pays == (sum(t) == 2 * top)
                if pays:
                    seen[turned] += 1
                    assert turned >= 2 and (turned != 2 or t[2] == t[3]) and (turned != 3 or t[1] + t[2] == t[3])
            elif pays:
                half.append(tuple(t))
    print("first positive fermion mode pays the vacuum, largest turn < 1/2: solutions by number of turned planes", dict(seen))
    print("largest turn = 1/2: solutions with a positive mode", half, "; S = 2M then means vacuum 0 and only zero modes")
    assert not half
    # massless scalars of a sector with three turned planes, no lattice momentum and no boson oscillator: r = t + integers, energy r^2/2 + E
    kinds = Counter()
    for n in (24, 30, 42):
        for k in combinations_with_replacement(range(1, n // 2 + 1), 3):
            t = [F(x, n) for x in k]
            e0 = -H + sum(x * (1 - x) for x in t) / 2
            zero = [m for m in product(range(-2, 3), repeat=3) if sum((x + y)**2 for x, y in zip(t, m, strict=True)) / 2 + e0 == 0]
            a, b = sum(t) == 2 * t[2], sum(t) == 1
            assert bool(zero) == (a or b)
            if zero:
                q = {abs(sum(s * (x + y) for s, x, y in zip(sg, t, m, strict=True))) for m in zero for sg in product((1, -1), repeat=3)
                     if sum(s * x for s, x in zip(sg, t, strict=True)).denominator == 1}
                assert q <= {0, 1} and 1 in q and (t[2] == H or q == {1})
                kinds["S = 2M" if a and not b else "S = 1" if b and not a else "both"] += 1
    print("a massless scalar of that kind exists exactly if S = 2M or S = 1:", dict(kinds), "; its common charge is 1 (0 or 1 with a half turn)")


def right_scalars(t):
    """(H-momentum in the inner planes, boson quanta per plane) of all massless NS states without spacetime index, lattice momentum zero."""
    e0, out = -H + sum(x * (1 - x) for x in t) / 2, []
    for m in product(range(-2, 3), repeat=3):
        r = [x + y for x, y in zip(t, m, strict=True)]
        left = -(sum(x * x for x in r) / 2 + e0)
        if left < 0:
            continue
        steps = [x for x in t for x in ((x, 1 - x) if x else (F(1),))]
        for n in product(range(7), repeat=len(steps)):
            if sum(a * b for a, b in zip(n, steps, strict=True)) == left:
                out.append((tuple(map(str, r)), sum(n)))
    return out


def higgs():
    found = defaultdict(dict)
    for k in combinations_with_replacement((1, 2, 3), 3):
        if np.lcm.reduce([F(x, 6).denominator for x in k]) != 6:
            continue
        for power in range(4):
            t = [min(power * x % 6, -power * x % 6) for x in k]
            t = [F(x, 6) for x in t]
            vac = ns(F(0)) + sum(map(ns, t))
            st = right_scalars(t)
            # energy zero with vacuum zero: the vacuum (or its zero modes) is the state, nothing positive pays
            found[power][k] = "none" if not st else "zero vacuum" if vac == 0 else "paid by " + "/".join(sorted({"boson" if n else "fermion" for _, n in st}))
    for power, x in found.items():
        print("power", power, {k: v for k, v in x.items() if v != "none"}, " none:", [k for k, v in x.items() if v == "none"])
    assert {k for k, v in found[1].items() if v != "none"} == {(1, 1, 2), (1, 2, 3)} and found[1][1, 1, 2].startswith("paid") and found[1][1, 2, 3] == "zero vacuum"
    # half 0 with whole sum: left-handed fermions q = -1/2 in powers 0 to 3 and q = 3/2 in power 0; scalars q = 1 in powers 0 to 3, q = -1 in 0, 3, 4, 5
    matter = [(a, b, c) for a in range(4) for b in range(a, 4) for c in range(4) if (a + b + c) % 6 == 0]
    force = [(0, b, c) for b in range(4) for c in (0, 3, 4, 5) if (b + c) % 6 == 0]
    print("powers (fermion, fermion, Higgs) of a direct coupling, two of matter type:", matter, " one of force type (first):", force)
    assert all(c for a, b, c in matter + force if 1 in (a, b) or 2 in (a, b))


def cache():
    import pickle
    n, d = Counter(), pickle.loads(Path(sys.argv[2]).read_bytes())
    for _, st, _ in d.values():
        for (_, b), x in st.items():
            for (_, _, r), k in x.items():
                kind = "fermion" if r[0].denominator == 2 else "vector" if r[0] else "scalar"
                q = sum(r[1:])
                n[b, kind, str(2 * r[0] * q if kind == "fermion" else abs(q))] += k
    print(len(d), "spectra of orbit 5; (half, kind, q at positive helicity or |q|):", dict(sorted(n.items())))
    assert set(n) == {(0, "scalar", "1"), (0, "vector", "0"), (0, "fermion", "-1/2"), (0, "fermion", "3/2"), (1, "scalar", "0"), (1, "fermion", "1/2"), (1, "fermion", "-3/2")}


if __name__ == "__main__":
    globals()[sys.argv[1]]()
