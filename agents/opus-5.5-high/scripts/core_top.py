# ruff: noqa: E501, E741
r"""CORE-12: which power of the turn holds the Higgs of the heavy top?  (report core-top.md, R10920 to R10939)

  rule      three-field couplings by powers for (0,1,1,2)/6, and what X = Y + colour centre + weak centre allows (X is Astra's vector, 29 Dec)
  block     power against colour and weak class when g = exp(2 pi i Y) sits in the E8 block
  strings   stored supersymmetric strings with the turn (1/6,1/6,1/3): rebuilt from (V, colour, weak, Y); powers (Q, u, H_u) of every allowed cubic up term
  tally     counts of the file written by strings
  value     powers of the first up mass of M41, M42, M46, M47
  thirds    energies per direction by power; a sector of pure thirds for every even D
  s610, m1  powers of the up couplings in the stored strings 610 and M1
  m27       X of M27: is it a lattice root, and which of the two generators breaks it?
Stored rows only, no search.  "Allowed" = momenta and right charges add to zero; the coefficient is not computed.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_top.py rule | block | thirds | strings | tally | m27 | s610 | m1 | value
"""
import itertools
import json
import sys
import time
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

DATA = Path(__file__).resolve().parents[1] / "data"
OUT = DATA / "core_top_strings.json"
NAMES = {"d4": {(18, 15, 22, 45, 56, 3): "M33", (17, 0, 9, 54, 26, 1): "M36", (17, 0, 33, 25, 24, 3): "M37", (18, 0, 37, 63, 110, 3): "M38", (18, 0, 52, 34, 51, 2): "M43", (17, 0, 43, 23, 72, 3): "M44"},
         "a5": {(34, 3, 419, 254, 12): "M34", (41, 2, 262, 179, 1): "M35", (29, 1, 289, 338, 17): "M39", (32, 2, 55, 44, 3): "M40"},
         "a4": {(10, 0, 108, 24, 162, 1): "M41", (15, 0, 175, 112, 102, 6): "M42", (7, 2, 88, 125, 105, 5): "M46", (7, 4, 196, 38, 97, 6): "M47"}}


def rule():
    t = [F(1, 6), F(1, 6), F(2, 3)]                                       # the supersymmetric lift: 1/6 + 1/6 - 1/3 = 0
    left = {0: [(1, 0, 0), (0, 1, 0), (0, 0, 1)]}                         # right charges h of the left-handed fields of power k: sum 1, h = k t mod 1, weight 1/2 with the vacuum
    for k in range(1, 6):
        s = [k * x % 1 for x in t]
        e = -F(1, 2) + sum(x * (1 - x) for x in s) / 2
        left[k] = [tuple(x + m for x, m in zip(s, n, strict=True)) for n in itertools.product((-1, 0, 1), repeat=3) if sum(s) + sum(n) == 1]
        left[k] = [h for h in left[k] if sum(x * x for x in h) / 2 + e <= 0]
    print("fields of one handedness, right charges by power:", {k: [tuple(map(str, h)) for h in v] for k, v in left.items()})
    cubic = Counter()
    for a, b, c in itertools.combinations_with_replacement(range(6), 3):
        for x, y, z in itertools.product(left[a], left[b], left[c]):
            if all(p + q + r == 1 for p, q, r in zip(x, y, z, strict=True)):
                cubic[a, b, c] += 1
    print("cubic terms by powers:", dict(cubic))
    assert set(cubic) == {(0, 0, 0), (0, 3, 3), (1, 2, 3), (2, 2, 2)}
    pairs = {h: sorted({tuple(sorted((k[i], k[j]))) for k in cubic for i, j, l in itertools.permutations(range(3)) if k[l] == h}) for h in range(4)}
    print("power of the Higgs: powers of (Q, u):", pairs)
    assert pairs[1] == [(2, 3)] and [h for h in range(4) if (2, 3) in pairs[h]] == [1]
    print("X = Y + T_colour + T_weak is a whole number on every field of standard electric charge.  If X is a vector of the left lattice, power k holds such a field only if k X.V is whole:")
    for d in (1, 2, 3, 6):
        ks = [k for k in range(4) if k % d == 0]
        ok = [k for k in cubic if set(k) <= set(ks)]
        print(f"  X.V of order {d}: powers {ks}, cubic terms {ok}, Higgs in power {sorted({x for k in ok for x in k})}")
        assert d == 1 or 1 not in ks


def block():
    """One E8 block cut by g = exp(2 pi i Y) into SU(6) x SU(3) x SU(2), g also in a second block, no shift added: which colour and weak class can power k hold at zero mass?
    E8 = classes (n, n, n) of A5 x A2 x A1; the shift has class (1, 0, 0) and norm 5/6 (R2452).  Power k: classes (n + k, n, n)."""
    a5 = lambda n: F((n % 6) * (6 - n % 6), 6)                            # noqa: E731   least norms of the classes
    a2 = lambda n: F(2, 3) if n % 3 else F(0)                             # noqa: E731
    a1 = lambda n: F(1, 2) if n % 2 else F(0)                             # noqa: E731
    assert all((a5(n) + a2(n) + a1(n)) % 2 == 0 for n in range(6)) and sum(1 for n in range(1, 6) if a5(n) + a2(n) + a1(n) == 2) == 5
    for k in range(4):
        cl = {n: a5(n + k) + a2(n) + a1(n) for n in range(6)}             # n = 0 at k = 0: singlet or adjoint
        low, room = min(cl.values()), []
        for n, x in sorted(cl.items(), key=lambda z: z[1]):
            if x + low <= 2:                                              # the other block pays at least `low`; massless on the left: norms + 2 x oscillators = 2
                room.append(f"SU(6) class {(n + k) % 6}, colour {'3' if n % 3 else '1'}, weak {'2' if n % 2 else '1'}, norm {x}")
        print(f"power {k}: least norm per block {low}; possible at zero mass: {room}")
        higgs = [n for n in cl if n % 3 == 0 and n % 2 and cl[n] + low <= 2]
        alone = [("3" if n % 3 else "1", "2" if n % 2 else "1") for n in cl if (n + k) % 6 == 0]
        print("   without SU(6) charge (colour, weak):", alone, "; colourless weak doublet possible:", bool(higgs))
        assert k == 0 or alone == [{1: ("3", "2"), 2: ("3", "1"), 3: ("1", "2")}[k]]
        assert bool(higgs) == (k != 1)


def rows():
    J = lambda f: json.loads((DATA / f"{f}.json").read_text())             # noqa: E731
    for s in J("sixth_susy")["strings"]:
        yield s["label"], "e6", s["V"], s["c"], s["w"], s["Y"], s["kY"]
    for r in J("sixth_lattices")["survivors"]:
        yield "sixth-lattices", r["tag"], r["V"], r["colour"], r["weak"], r["y"], r["k_Y"]
    for f, k, t in (("forces_filter", "pass both", "list"), ("guarded_build_lists", "rows", "list"), ("low_ky_strings", "pass", "lattice"), ("low_ky2_a4_screen", "strings", None), ("low_ky2_hits", None, None), ("m46_children", "parents", "tag"), ("one_heavy_parents", None, "tag")):
        for r in J(f)[k] if k else J(f):
            if "V" not in r:
                continue
            yield f.replace("_", "-"), r[t] if t else "a4", r["V"], r["c"], r["w"], r["y"], r["kY"]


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
    for a, b in itertools.product(range(6), range(2)):
        for p, _, x, bos, en in M.states(a, b):
            if abs(en) < 1e-6 and p.any():
                if not bos and x[0] > 0:
                    fer.append((a, b, p))
                elif bos and abs(x[0]) < .4:
                    sca.append((a, b, p))
                elif bos:
                    vec.append(p)
    vec = np.unique(np.round(np.array(vec), 6), axis=0)
    fac = factors(vec)
    P = np.array([s[2] for s in fer])
    w = fac[sol["w"]][1]
    c, _ = orient(P, fac[sol["c"]][1], w)
    Y = np.array(sol["Y"][0]["vector"])
    lab = lambda p, y: (*np.round(c @ p).astype(int).tolist(), round(float(w[0] @ p)), round(6 * float(y @ p)))      # noqa: E731
    n = sum(lab(p, Y) == (1, 0, 1, 1) for p in P) - sum(lab(p, Y) == (-1, 0, 1, -1) for p in P)
    Y = Y if n == 3 else -Y
    assert sum(lab(p, Y) == (1, 0, 1, 1) for p in P) - sum(lab(p, Y) == (-1, 0, 1, -1) for p in P) == 3
    X = Y + c[0] / 3 + 2 * c[1] / 3 + w[0] / 2
    parts, k = [], 0
    for v in r["v"]:                                                      # E8, E8, E6: is X one of the roots?
        parts.append(X[k:k + len(v)])
        k += len(v)
    from turn_theorem_spectrum import L8, LX
    on = [i for i, x in enumerate(parts) if np.abs(x).max() > 1e-6]
    R = [L8.R, L8.R, LX["E6"].R]
    root = len(on) == 1 and bool((np.abs(R[on[0]] - parts[on[0]]).max(1) < 1e-5).any())
    print("M27: k_Y", round(float(2 * Y @ Y), 5), " |X|^2", round(float(X @ X), 5), " parts with X", on, " X is a root:", root)
    print("  levels: colour", round(2 / float(c[0] @ c[0]), 3), "weak", round(2 / float(w[0] @ w[0]), 3), "(long roots of length 2: level 1)")
    print("  X.V =", F(float(X @ M.V)).limit_denominator(12), "  X.U =", F(float(X @ M.U)).limit_denominator(12), " X among the massless vectors:", bool((np.abs(vec - X).max(1) < 1e-4).any()))
    names = {"Q": (1, 0, 1, 1), "uc": (-1, 0, 0, -4), "dc": (-1, 0, 0, 2), "L": (0, 0, 1, -3), "ec": (0, 0, 0, 6)}
    for k, z in names.items():
        print("  ", k, "(power, half):", dict(sorted(Counter((a, b) for a, b, p in fer if lab(p, Y) == z).items())))
    print("   Higgs doublets, one component Y = +1/2 (power, half):", dict(sorted(Counter((a, b) for a, b, p in sca if lab(p, Y) == (0, 0, 1, 3)).items())))
    frac = lambda st: {k: sorted(v) for k, v in sorted(_group(((a, b), str(F(float(X @ p) % 1).limit_denominator(12) % 1)) for a, b, p in st).items())}      # noqa: E731
    print("   X.p modulo 1 by (power, half), fermions:", frac(fer), "\n   scalars:", frac(sca))


def _group(z):
    out = {}
    for a, b in z:
        out.setdefault(a, set()).add(b)
    return out


def s610():
    import e6_no_susy_yukawa as y
    d = json.loads(y.DATA.read_text())
    gi = np.array(json.loads((DATA / "e6_no_susy_orbits.json").read_text())["ginv"])
    m = y.Model(d["rows"], gi, [np.array(c) for c in d["colour"]], np.array(d["weak"]))
    k = Counter()
    for i in m.pick(m.F, (1, 0), 1, 1):
        for j in m.pick(m.F, (-1, 0), 0, -4):
            for s in m.cubic(m.F[i], m.F[j]):
                if m.S[s]["col"] == (0, 0):
                    k[m.F[i]["a"], m.F[j]["a"], m.S[s]["a"]] += 1
    print("610, turn (1,2,3)/6: allowed up couplings by powers (Q, u, Higgs):", dict(sorted(k.items())))


def value():
    """M41, M42, M46, M47: powers of the first up mass, which needs one value (fields from low_ky2_planes.json and one-heavy-lowky.md)."""
    from sixth_lattices_tests import model
    J = lambda f: json.loads((DATA / f"{f}.json").read_text())            # noqa: E731
    for r in [*J("one_heavy_parents")[:2], *J("m46_children")["parents"]]:
        M = model(r["tag"], r | {"V": tuple(r["V"]), "y": np.array(r["y"])})
        a, out = M.at, Counter()
        for i, j, h in itertools.product(a["Q+"], a["u"], a["Hu-"]):
            for n in a["N"]:
                if np.abs(M.P[[i, j, h, n]].sum(0)).max() < 1e-6 and M.K[[i, j, h, n]].sum() % 6 == 0:
                    out["Q u H N " + "".join(str(M.K[x]) for x in (i, j, h, n)) + f" H field {h}"] += 1
        print(r["name"], "one value, left momentum and power only:", dict(sorted(out.items())))


def m1():
    """Up couplings of M1 = 551D40AD725A by sector: r = right charges in sixths (the turn of the sector)."""
    d = json.loads((DATA / "a2cubed_551D40AD725A_fields.json").read_text())
    G, f = np.array(d["gram"]), d["fields"]
    q, r, pr = (np.array([x[k] for x in f]) for k in ("charge", "r", "pr"))
    a, b, w = np.array(d["sm roots a, b, w"])
    lab = lambda v: 2 * (q @ G @ v) / (v @ G @ v)                         # noqa: E731
    L = np.round(np.c_[lab(a), lab(b), lab(w), 6 * q @ G @ np.array(d["6Y functional (6 q gram y / 432)"]) / 432]).astype(int)
    for s in (1, -1):
        Q, U, H = ([i for i in range(len(f)) if tuple(L[i]) == t] for t in ((-1, 0, s, 1), (1, 0, 0, -4), (0, 0, -s, 3)))
        ok = [(i, j, h) for i, j, h in itertools.product(Q, U, H) if (r[i] + r[j] + r[h] == 6).all() and not (q[i] + q[j] + q[h]).any() and not (pr[i] + pr[j] + pr[h]).any()]
        print("M1 up couplings, fields and sectors (sixths):", [([(f[z]["m"], f[z]["h"]) for z in t], [tuple(r[z].tolist()) for z in t]) for t in ok], " all H_u sectors:", sorted(tuple(r[h].tolist()) for h in H))


def thirds():
    """Energies per real direction in the NS sector of a turn t: boson, partner; the powers of (0,1,1,2)/6; a sector of pure thirds for every even D."""
    b = lambda t: -F(1, 24) + t * (1 - t) / 4                             # noqa: E731
    f = lambda t: -F(1, 48) + t * t / 4                                   # noqa: E731
    assert (b(F(0)), f(F(0)), b(F(1, 3)), f(F(1, 3)), b(F(1, 6)), f(F(1, 6))) == (-F(1, 24), -F(1, 48), F(1, 72), F(1, 144), -F(1, 144), -F(1, 72))
    for k in range(4):
        ts = [min(k * x % 6, -k * x % 6) for x in (0, 1, 1, 2)]
        c = Counter((str(b(F(x, 6))), str(f(F(x, 6)))) for x in ts for _ in (0, 1))
        v = sum(2 * (b(F(x, 6)) + f(F(x, 6))) for x in ts)
        print(f"power {k}: turns {ts}/6, directions with (boson, partner): {dict(c)}; vacuum {v}, first partner mode {F(1, 2) - F(max(ts), 6)}")
    for m in (2, 3, 4, 5, 6):                                             # one angle only, 1/2 >= t: still n, turned 8 - n, zero vacuum
        s = [n for n in range(0, 8, 2) if n * (b(F(0)) + f(F(0))) + (8 - n) * (b(F(1, m)) + f(F(1, m))) == 0]
        print(f"all turned planes by 1/{m}: a turned direction gives back {-(b(F(1, m)) + f(F(1, m))) / (b(F(0)) + f(F(0)))} of a still one; zero vacuum with still directions {s}")
        assert s == {2: [4], 3: [2], 4: [0]}.get(m, [])
    assert [m for m in range(2, 200) if -(b(F(1, m)) + f(F(1, m))) / (b(F(0)) + f(F(0))) == F(1, m)] == [3]      # 4/m - 1 = 1/m
    for n in range(0, 10, 2):
        v = -n * F(1, 16) + (8 - n) * F(1, 48)
        assert v == -F(n - 2, 12)
        print(f"thirds only, D = {n + 2}: vacuum {v}; a massless scalar has to pay {-v}")
    assert F(8, 1 + 3) == F(24, (1 + 2) * (1 + 3)) == 2


def tally():
    d = json.loads(OUT.read_text())
    H = lambda r: {int(k[2]) for k in r["up terms (Q u H)"]}              # noqa: E731
    print(len(d), "different stored strings;", sum(r["X root"] for r in d), "with X a lattice root;", sum(abs(r["kY"] - 5 / 3) < 1e-3 for r in d), "with k_Y = 5/3")
    up = [r for r in d if r["up terms (Q u H)"]]
    print(len(up), "with an allowed cubic up term; by set of types", Counter(tuple(r["up terms (Q u H)"]) for r in up).most_common())
    for a, x in (("all", up), *((t, [r for r in up if r["lattice"] == t]) for t in sorted({r["lattice"] for r in up}))):
        print(f"  {a}: {len(x)} strings; Higgs of some up term in power", {h: sum(h in H(r) for r in x) for h in range(4)}, "; only in power 1:", sum(H(r) == {1} for r in x))
    print("without cubic up term:", len(d) - len(up))
    print("strings with a massless doublet H_u in power 1:", sum(r["H of power 1"] > 0 for r in d), "of them with an up term using it:", sum(1 in H(r) for r in d))
    print("heavy ups that one Higgs field allows, by power of the Higgs:", {h: dict(sorted(Counter(r["ups by one H"][str(h)] for r in up if str(h) in r["ups by one H"]).items())) for h in range(4)})
    print("k_Y = 5/3 with colour and weak in one component of the lattice:", sum(r["one component"] and abs(r["kY"] - 5 / 3) < 1e-3 for r in d))
    one = [r for r in d if 1 in H(r)]
    print("k_Y of the strings whose up Higgs is in power 1:", sorted(Counter(r["kY"] for r in one).items()))
    assert not any(r["X root"] for r in one)
    for r in d:
        if r["name"]:
            print("  ", r["name"], r["lattice"], r["V"], "k_Y", r["kY"], "|X|^2", r["|X|^2"], r["up terms (Q u H)"], r["powers"])


def centre(M):
    """T_colour + T_weak as a vector: whole on standard charges together with Y (Q: 1/6 + 1/3 + 1/2 = 1)."""
    return M.c[0] / 3 + 2 * M.c[1] / 3 + M.w[0] / 2                       # Dynkin labels (1,0) -> 1/3, (0,1) -> 2/3, weak doublet -> 1/2


def strings():
    from sixth_lattices_tests import model
    from sixth_susy_yukawa import Model
    t0, seen, out = time.time(), set(), []
    for src, tag, V, c, w, y, kY in rows():
        key = (tag, tuple(V), str(c), str(w), tuple(np.round(y, 4) + 0.))
        if tag == "e6" and len(y) != 33:
            print("skipped, Y in another basis:", src, V)
            continue
        if key in seen:
            continue
        seen.add(key)
        try:
            M = Model("e6", V, c, w, np.array(y)) if tag == "e6" else model(tag, {"V": tuple(V), "c": tuple(c), "w": tuple(w), "y": np.array(y), "kY": kY})
        except AssertionError:
            print("not rebuilt:", src, tag, V)
            continue
        a = M.at
        T = M.cubic(a["Q+"], a["u"], a["Hu-"])
        k = Counter("".join(str(int(M.K[x])) for x in (a["Q+"][i], a["u"][j], a["Hu-"][l])) for i, j, l in T)
        x = M.Y + centre(M)
        whole = np.abs((M.P @ x)[np.concatenate([a["Q+"], a["u"], a["d"], a["Hu-"], a["e"]])] % 1 - .5).min() > .499
        assert whole
        roots = lattice_roots(M)
        isroot = bool(len(roots)) and bool((np.abs(roots - x).max(1) < 1e-4).any())
        xv = float(x @ shift(M)) if isroot else None
        heavy = {}                                                        # largest number of up quarks that one single Higgs field can make heavy, by its power (perfect matching: upper bound of the rank)
        for l in {l for *_, l in T}:
            e = [(i, j) for i, j, z in T if z == l]
            m = np.zeros((len(a["Q+"]), len(a["u"])))
            m[tuple(np.array(e).T)] = 1
            i, j = linear_sum_assignment(-m)
            h = int(M.K[a["Hu-"][l]])
            heavy[h] = max(heavy.get(h, 0), int(m[i, j].sum()))
        name = NAMES.get(tag, {}).get(tuple(V), {"S1": "M30", "S3": "M31"}.get(src, ""))
        out.append({"source": src, "lattice": tag, "V": list(map(int, V)), "c": c, "w": w, "name": name, "kY": round(kY, 5), "|X|^2": round(float(x @ x), 4), "X root": isroot, "X.V": None if xv is None else str(F(xv).limit_denominator(6)),
                    "up terms (Q u H)": dict(sorted(k.items())), "powers": {n: dict(sorted(Counter(int(M.K[i]) for i in a[n]).items())) for n in ("Q+", "u", "Hu-")}, "ups by one H": dict(sorted(heavy.items())), "one component": bool(tag != "e6" and c[0] == w[0]), "H of power 1": int((M.K[a["Hu-"]] == 1).sum())})
        assert abs(x @ x - kY / 2 - 7 / 6) < 1e-4
        if len(out) % 50 == 0 or name:
            print(len(out), round(time.time() - t0), "s", src, tag, V, name, round(kY, 3), "X root", isroot, xv, dict(k), out[-1]["powers"], flush=True)
            json.dump(out, open(OUT, "w"), separators=(",", ":"))
    json.dump(out, open(OUT, "w"), separators=(",", ":"))


def shift(M):
    import sixth_lattices_engine as Q
    return np.concatenate([Q.E.comp(t)[4][i][1] for t, i in zip(M.L.types, M.V, strict=True)])


def lattice_roots(M):
    import sixth_lattices_engine as Q
    out = []
    for i, t in enumerate(M.L.types):
        r = Q.E.comp(t)[0]
        if len(r):
            out.append(np.pad(r, ((0, 0), (M.L.off[i], M.L.off[-1] - M.L.off[i + 1]))))
    return np.vstack(out)


if __name__ == "__main__":
    globals()[sys.argv[1]]()
