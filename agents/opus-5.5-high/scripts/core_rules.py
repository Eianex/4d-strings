# ruff: noqa: E501
"""CORE-13: which symmetries the third step, turn (0,1,1,2)/6, leaves in four dimensions (report core-rules.md, R10940 to R10959).

  group     turns of the right lattice E6 that commute with the third-step turn: what they do to the three planes and to W
  number    the power of the turn as a gauge charge: element z of the left lattice with 6 z.P = power, for M30, M43 and M27; neutral fields by power; colour and weak sums
  quartic   M30: terms of W with four fields exist, so the class "matter, mod 3" is not conserved beyond three fields
  powers    one family with its three Yukawas: which proton, neutrino and mu operators the sixth-power rule can allow or forbid
  halves    tree-level sums of the common charge for the four proton contacts and for one or two Higgs doublets, all 32 choices of halves
  contacts  M30, M43 and M27: proton contacts of four massless fermions allowed at tree level with no value switched on
  meson     p -> e eta over p -> e pi0 for the two kinds of contact, matrix elements of arXiv:1705.01338
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_rules.py PART
"""
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
SM = {"Q": ("3", 2, 1), "u": ("3b", 1, -4), "d": ("3b", 1, 2), "L": ("1", 2, -3), "e": ("1", 1, 6)}


def group():
    from m30_engine import e6_right
    s = e6_right()[0]
    c = np.round(s @ s.T).astype(int)
    gens = []
    for i in range(6):
        m = np.eye(6, dtype=int)
        m[:, i] -= c[:, i]
        gens.append(m)
    one = np.eye(6, dtype=int)
    seen, new = {one.tobytes(): one}, [one]
    while new:
        nn = []
        for a in new:
            for g in gens:
                b = a @ g
                if b.tobytes() not in seen:
                    seen[b.tobytes()] = b
                    nn.append(b)
        new = nn
    weyl = list(seen.values())
    want = np.round(np.polymul(np.polymul([1, -1, 1], [1, -1, 1]), [1, 1, 1]))
    th = next(m for m in weyl if np.trace(m) == 1 and np.allclose(np.poly(m), want))
    cen = [m for m in weyl if (m @ th == th @ m).all()]
    ev, vec = np.linalg.eig(th.astype(complex))
    w = np.exp(2j * np.pi / 6)
    pair, one3 = vec[:, abs(ev - w) < 1e-6], vec[:, abs(ev - w**-2) < 1e-6]    # turn (1/6, 1/6, -1/3): sum zero
    assert pair.shape[1] == 2 and one3.shape[1] == 1

    def act(m):
        a = np.linalg.lstsq(pair, m @ pair, rcond=None)[0]
        b = np.linalg.lstsq(one3, m @ one3, rcond=None)[0][0, 0]
        return a, b

    def order(m):
        x, n = m, 1
        while not (x == one).all():
            x, n = x @ m, n + 1
        return n
    tab, still = Counter(), []
    for m in cen:
        a, b = act(m)
        d = np.linalg.det(a) * b
        turn = np.angle(d) / 2 / np.pi % 1
        assert abs(3 * turn - round(3 * turn)) < 1e-6
        tab[order(m), round(3 * turn) % 3] += 1
        if abs(b - 1) < 1e-6 and round(3 * turn) % 3 == 0:
            still.append((order(m), a))
    print("Weyl group", len(weyl), " commuting with the turn", len(cen), " (order, turn of W in thirds): number", dict(sorted(tab.items())))
    print("leave W and the 1/3 plane alone:", len(still), "elements of orders", dict(sorted(Counter(o for o, _ in still).items())))
    q8 = [a for _, a in still]
    assert len(cen) == 72 and len(q8) == 8 and Counter(o for o, _ in still) == {1: 1, 2: 1, 4: 6}
    irr = sum(abs(np.trace(a))**2 for a in q8) / 8
    assert abs(irr - 1) < 1e-9
    print("on the two 1/6 planes these eight act as the quaternion group, one irreducible doublet (norm of its character", round(irr, 6), ")")
    # these matrices act on Dynkin labels: (m - 1) of any weight must be a root vector, that is a whole combination of the columns of c
    dual = np.linalg.inv(c.astype(float))
    for m in cen:
        x = dual @ (m - one)
        assert np.abs(x - np.round(x)).max() < 1e-6
    print("every one is trivial on the three classes shared with the left side; -1 is not, and turns W by a half")


def load(name):
    import sixth_lattices_engine  # noqa: F401, I001  (first: adds D4 to the lattices)
    from core_mode_matter import load as f
    return f(name)


def lattice_generators(L):
    """Simple roots and one vector of every glue word of the left lattice (right class 0)."""
    from nosusy_e6_engine import comp
    from nosusy_e6_engine import lattice as lat
    rows = []
    for i, t in enumerate(L.types):
        for r in comp(t)[1]:
            x = np.zeros(L.off[-1])
            x[L.off[i]:L.off[i + 1]] = r
            rows.append(x)
    for word, j in L.star:
        if j == 0:
            x = []
            for t, g in zip(L.types, word, strict=True):
                rep = lat(t, g)
                x.append(rep[(rep * rep).sum(1).argmin()])
            rows.append(np.concatenate(x))
    return rows


def element(gens, V):
    """z in L with z.V = 1/6 mod 1, by adding generators."""
    z, val = np.zeros(len(V)), 0
    for g in gens:
        n = 6 * g @ V
        assert abs(n - round(n)) < 1e-5
        n = round(n) % 6
        for a, b in product(range(6), repeat=2):
            if gcd(a * val + b * n, 6) < gcd(val, 6):
                z, val = a * z + b * g, (a * val + b * n) % 6
                break
        if gcd(val, 6) == 1:
            break
    print("  smallest step of the power seen by the left lattice:", gcd(val, 6), "sixth")
    assert gcd(val, 6) == 1
    return z * (1 if val == 1 else 5)


def number():
    for name in ("M30", "M43"):
        s = load(name)
        print(name)
        z = element(lattice_generators(s.L), s.V)
        x = 6 * s.P @ z
        assert np.abs(x - x.round()).max() < 1e-5 and ((x.round().astype(int) - s.k) % 6 == 0).all()
        print("  6 z.P = power mod 6 for all", len(s.P), "massless fields: the power is a gauge charge")
        neutral = [i for i, kd in enumerate(s.kind) if kd == ("1", 1, 0)]
        print("  Standard Model neutral fields by power:", dict(sorted(Counter(int(s.k[i]) for i in neutral).items())))
        d = {"1": 1, "3": 3, "3b": 3}
        col = sum(F(int(k), kd[1] * d[kd[0]]) * kd[1] for kd, k in zip(s.kind, s.k, strict=True) if kd[0] != "1")
        weak = sum(F(int(k), kd[1] * d[kd[0]]) * d[kd[0]] for kd, k in zip(s.kind, s.k, strict=True) if kd[1] == 2)
        print("  sum of the power over colour triplets", col, " over weak doublets", weak, " mod 6:", col % 6, weak % 6)
    M, fer, _, _ = m27()
    print("M27")
    from turn_theorem_spectrum import L8, LX
    n = [0, *np.cumsum([len(M.v[i]) for i in range(3)])]
    gens = []
    for i, R in enumerate((L8.R, L8.R, LX["E6"].R)):
        for r in R:
            x = np.zeros(n[-1])
            x[n[i]:n[i + 1]] = r
            gens.append(x)
    z = element(gens, M.V)
    U = 2 * z @ M.U
    print("  z.U in halves:", round(float(U), 6))
    bad = Counter((round(6 * float(f[2] @ z) - f[0] - 3 * f[1] * round(U)) % 6) for f in fer)
    print("  6 z.P - power - (part of h) mod 6 over", len(fer), "fermions:", dict(bad))
    assert set(bad) == {0}


def m27():
    from nosusy_e6_scan import orient
    from origin22_half import factors
    from turn_theorem_sixh import Six
    d = json.loads((DATA / "nosusy_sixth.json").read_text())
    at = [14, 76, 94, 1]
    r = next(x for x in d["shifts"] if x["i"] == at)
    sol = next(x for x in d["three complete families without odd scalar"] if x["i"] == at)["sols"][0]
    M = Six([np.array(x) for x in r["v"]], [np.array(x) for x in r["u"]])
    fer, vec = [], []
    for a, b in product(range(6), range(2)):
        for p, k, x, bos, en in M.states(a, b):
            if en > 1e-6 or not p.any():
                continue
            if not bos and x[0] > 0:
                fer.append((a, b, p, np.r_[k, x[1:]]))
            elif bos and abs(x[0]) > .6:
                vec.append(p)
    fac = factors(np.unique(np.round(np.array(vec), 6), axis=0))
    w = fac[sol["w"]][1]
    c, _ = orient(np.array([f[2] for f in fer]), fac[sol["c"]][1], w)
    Y = np.array(sol["Y"][0]["vector"])
    lab = [(tuple(np.round(c @ f[2]).astype(int).tolist()), round(float(w[0] @ f[2])), round(6 * float(Y @ f[2]))) for f in fer]
    sg = 1 if sum(x == ((1, 0), 1, 1) for x in lab) - sum(x == ((-1, 0), 1, -1) for x in lab) == 3 else -1
    kind = []
    for col, t, y in lab:
        n = "1" if col == (0, 0) else "3" if col in ((1, 0), (-1, 1), (0, -1)) else "3b" if col in ((-1, 0), (1, -1), (0, 1)) else "?"
        kind.append((n, abs(t) + 1, sg * y))
    return M, fer, kind, sg


def quartic():
    s = load("M30")
    key = lambda x: tuple(np.round(24 * x).astype(int).tolist())   # noqa: E731
    from m30_engine import PHI, RHO, S6, short
    roots = np.array([r for r in short(S6, 0 * RHO, 2.0) if r @ r > 1])
    X = np.hstack([s.P, s.q, s.H])
    n = len(X)
    i, j = np.triu_indices(n)
    two = defaultdict(list)
    for a, b in zip(i, j, strict=True):
        two[key(X[a, :-9] + X[b, :-9])].append((a, b))
    found, seen = Counter(), 0
    ex = None
    for k, lst in two.items():
        other = two.get(tuple(-x for x in k))
        if not other or k > tuple(-x for x in k):
            continue
        A, B = np.array(lst), np.array(other)
        qa, qb = X[A[:, 0], -9:] + X[A[:, 1], -9:], X[B[:, 0], -9:] + X[B[:, 1], -9:]
        for ia in range(len(A)):
            t = qa[ia] + qb
            dh = t[:, 6:] - 1
            ok = (dh > -1e-6).all(1) & (np.abs(dh.sum(1) - 1) < 1e-6) & (np.abs((t[:, :6]**2).sum(1) - 2) < 1e-5)
            for m in np.flatnonzero(ok):
                a = int(np.argmax(dh[m]))
                r = -t[m, :6]
                if abs(r @ RHO / 6 - PHI[a] - round(r @ RHO / 6 - PHI[a])) > 1e-6 and abs(r @ RHO / 6 + PHI[a] - round(r @ RHO / 6 + PHI[a])) > 1e-6:
                    continue
                assert np.abs(roots - r).max(1).min() < 1e-6
                q = tuple(sorted(map(int, (*A[ia], *B[m]))))
                seen += 1
                assert sum(int(s.k[x]) for x in q) % 6 == 0
                found[tuple(sorted(int(s.k[x]) for x in q))] += 1
                ex = ex or q
    print("M30, four-field terms of W that pass charges, power, H-momentum with one picture change and the coarse root rule:", seen > 0, " powers:", dict(sorted(found.items())))
    print("  example", ex, [s.kind[x] for x in ex], "common charge 4 = 3 + 1: matter classes add to 1 mod 3, not 0")


def powers():
    """Left-handed fields have powers 0 to 3 (supersymmetric string, one matter class); W needs total 0 mod 6."""
    ops = {"QQQL": lambda Q, u, d, L, e, Hu, Hd: 3 * Q + L, "uude": lambda Q, u, d, L, e, Hu, Hd: 2 * u + d + e, "udd": lambda Q, u, d, L, e, Hu, Hd: u + 2 * d,
           "QLd": lambda Q, u, d, L, e, Hu, Hd: Q + L + d, "LLe": lambda Q, u, d, L, e, Hu, Hd: 2 * L + e, "QQu*e*": lambda Q, u, d, L, e, Hu, Hd: 2 * Q - u - e,
           "QLu*d*": lambda Q, u, d, L, e, Hu, Hd: Q + L - u - d, "LLHuHu": lambda Q, u, d, L, e, Hu, Hd: 2 * L + 2 * Hu, "mu HuHd": lambda Q, u, d, L, e, Hu, Hd: Hu + Hd}
    n, ok, pat = 0, Counter(), Counter()
    for x in product(range(4), repeat=7):
        Q, u, d, L, e, Hu, Hd = x
        if (Q + u + Hu) % 6 or (Q + d + Hd) % 6 or (L + e + Hd) % 6:
            continue
        n += 1
        v = {k: f(*x) % 6 for k, f in ops.items()}
        assert (v["QQQL"] + v["uude"] + 2 * v["mu HuHd"]) % 6 == 0
        for k in ops:
            ok[k] += v[k] == 0
        pat[tuple(k for k in ("QQQL", "uude", "udd", "QLd") if v[k] == 0)] += 1
    print("choices of powers (0 to 3) for Q u d L e Hu Hd with the three Yukawas:", n)
    print("  of them allow:", dict(ok))
    print("  patterns of proton terms allowed in W:", {"+".join(k) or "none": v for k, v in sorted(pat.items())})
    assert all(0 < ok[k] < n for k in ops)
    none = [x for x in product(range(4), repeat=7) if not ((x[0] + x[1] + x[5]) % 6 or (x[0] + x[2] + x[6]) % 6 or (x[3] + x[4] + x[6]) % 6)
            and all(ops[k](*x) % 6 for k in ("QQQL", "uude", "udd", "QLd", "LLe", "QQu*e*", "QLu*d*"))]
    print("  all seven baryon or lepton terms forbidden:", len(none), none[:4])


def halves():
    half = F(1, 2)
    ops = {"QQQL": "QQQL", "uude": "uude", "QQu*e*": "QQ-u-e", "QLu*d*": "QL-u-d"}

    def total(w, q):
        s, sg = F(0), 1
        for c in w:
            if c == "-":
                sg = -1
            else:
                s, sg = s + sg * q[c], 1
        return s
    single, tab = [], Counter()
    for bits in product((0, 1), repeat=5):
        q = {c: (half if b else -half) for c, b in zip("QudLe", bits, strict=True)}
        allowed = tuple(k for k, w in ops.items() if total(w, q) == 0)
        up, down, lep = -(q["Q"] + q["u"]), -(q["Q"] + q["d"]), -(q["L"] + q["e"])
        assert ("QQQL" not in allowed)                                   # 3 a + b = 0 has no solution with a, b = +-1/2
        if up == -down:                                                 # the same doublet h gives up masses and h* down masses
            single.append(bits)
            assert q["u"] == q["d"] == -q["Q"] and not allowed          # then no proton contact at tree level either
        kind = "one doublet" if up == -down and lep == down else "leptons with the down doublet" if lep == down and up == down else "leptons with the up doublet" if lep == -up and up == down else "other"
        tab[kind, allowed] += 1
        if len(set(bits)) == 1:
            print("all in half", bits[0], ": proton contacts allowed at tree level:", allowed, " charge of the Higgs of up, down, lepton:", str(up), str(down), str(lep), "->", kind)
            assert allowed == ("QQu*e*", "QLu*d*") and up == down == lep
    print("one doublet can feed up and down at tree level only if u and d are both in the half opposite to Q, and then all four contacts vanish (Q u d L e):", single)
    for k, v in sorted(tab.items(), key=str):
        print("  ", v, k)


def contacts():
    for name in ("M30", "M43", "M27"):
        if name == "M27":
            _, fer, kind, _ = m27()
            X = np.array([np.r_[f[2], f[3]] for f in fer])
            lab = Counter(f[1] for f, k in zip(fer, kind, strict=True) if k == SM["Q"])
            print("M27: Q by half", dict(lab))
            net = {}
            for n, (c, w, y) in SM.items():
                x = Counter()
                for f, k in zip(fer, kind, strict=True):
                    q = round(float(f[3][-3:].sum()), 2)
                    x[q] += (k == (c, w, y)) - (k == ({"3": "3b", "3b": "3", "1": "1"}[c], w, -y))
                net[n] = {q: F(v, w * (1 if c == "1" else 3)) for q, v in x.items() if v}
            print("M27: net number by common charge of the left-handed state", {n: {q: str(v) for q, v in x.items()} for n, x in net.items()})
            assert all(set(x) == {-.5} for x in net.values())
        else:
            s = load(name)
            kind, X = s.kind, np.hstack([s.P, s.q, s.H - .5])             # fermion partners
        ix = {k: [i for i, x in enumerate(kind) if x == v] for k, v in SM.items()}
        key = lambda x: tuple((np.round(72 * x).astype(int)).tolist())    # noqa: E731
        res = {}
        for op, (a, b, c, d, sg) in {"QQQL": (*"QQQL", 1), "uude": (*"uude", 1), "QQu*e*": (*"QQue", -1), "QLu*d*": (*"QLud", -1)}.items():
            left = Counter(key(X[i] + X[j]) for i in ix[a] for j in ix[b] if a != b or i <= j)
            right = Counter(key(-sg * (X[i] + X[j])) for i in ix[c] for j in ix[d])
            res[op] = sum(n * right[k] for k, n in left.items())
        print(name, {k: len(v) for k, v in ix.items()}, " contacts allowed by all charges at tree level:", res)
        assert res["QQQL"] == res["uude"] == 0


def meson():
    mp, mpi, meta = .93827, .13498, .54786
    ps = ((1 - (meta / mp)**2) / (1 - (mpi / mp)**2))**2
    for n, a, b in (("mixed hands, (ud)R uL", .006, -.131), ("one hand, (ud)L uL", .113, .134)):
        print(n, " rate(e eta)/rate(e pi0) =", round((a / b)**2 * ps, 4))
    D, f = .80, .47
    print("lowest-order formula:", round(((1 + D - 3 * f) / 6**.5 / ((1 + D + f) / 2**.5))**2 * ps, 4), round(((3 - D + 3 * f) / 6**.5 / ((1 + D + f) / 2**.5))**2 * ps, 4))
    hi = (.006 + .003 + .002) / .131
    print("mixed hands, value plus both errors added:", round(hi**2 * ps, 4))


if __name__ == "__main__":
    print("==", sys.argv[1])
    globals()[sys.argv[1]]()
