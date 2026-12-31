# ruff: noqa: E501, E731, E741
"""build-rule3: one rule of order three for the light Higgs, the new pairs at m and the masses  (R18079, R18181-R18189, R18260-R18269)

sum  : the sum rules, by trying every assignment of numbers (W, families, Higgs, neutrinos) and reading what the anomaly asks from the light pairs
shop [MORE] : contents at m that join the forces (one loop), then those the sum rules allow; MORE = 1: colour has one W more of anomaly, as in the E6 mothers
gap  : the same for a rule of any order M: weak minus colour of the anomaly against the difference b2 - b3 of the light content; least miss for each b2 - b3
tilt : for the contents that the rule allows, how much later the heavy doublets must come in than the heavy triplets
turns : for which turns the rule exists
bridge : the sum rule when some masses go through the new pairs at m and a neutral with a value near m
decay: with equal families, which couplings that break the proton the rule forbids
Numbers modulo 3 for scalars; W has r = 1 or 2; a fermion has q - s with 2 s = r, a gaugino s.  2 A = 2 C s + sum of index (1 for a triplet or doublet) x (q - s).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_rule3.py COMMAND
"""
import collections
import itertools
import math
import sys

import numpy as np
from build_cube import P2, Z, plain

C = collections.Counter
KIND = ("d", "u", "Q", "e", "D", "T", "O")                      # pairs at m: triplets of charge 1/3 and 2/3, quark doublets, charged singlets, doublets beyond the Higgs, a weak triplet, a colour octet
SLOPE = dict(zip(KIND, np.array([[.4, 0, 1], [1.6, 0, 1], [.2, 3, 2], [1.2, 0, 0], [.6, 1, 0], [0, 2, 0], [0, 0, 3]]), strict=True))
SUSY = np.array([6.6, 1, -3])
MOST = (6, 2, 3, 2, 4, 1, 1)


def anomaly():
    """{(H, neutrino numbers equal?, sum of lepton numbers): (what 2 A colour and weak ask)} from every assignment with the nine masses allowed"""
    out = collections.defaultdict(set)
    for r in (1, 2):
        s = 2 * r % 3
        for hu, hd in itertools.product(range(3), repeat=2):
            H = (hu + hd) * r % 3                                 # in units of r (r r = 1 modulo 3)
            for q in itertools.product(range(3), repeat=3):       # u, d, e numbers follow from q, l and the masses, family by family
                u, d = [(r - a - hu) % 3 for a in q], [(r - a - hd) % 3 for a in q]
                A3 = 6 * s + sum(2 * (a - s) for a in q) + sum(b - s for b in u + d)
                for l in itertools.product(range(3), repeat=3):
                    A2 = 4 * s + sum(3 * (a - s) for a in q) + sum(b - s for b in l) + hu + hd - 2 * s
                    seen = np.array([[(a + b + 2 * hu - r) % 3 == 0 for b in l] for a in l])
                    out[H, neutrinos(seen)].add((A3 * r % 3, A2 * r % 3))
    return out


def neutrinos(M):
    """largest rank that the allowed entries give, and whether every entry is there"""
    rng = np.random.default_rng(1)
    v = rng.normal(size=(3, 3))
    v = (v + v.T) * M
    n = int(np.linalg.matrix_rank(v))
    return "three masses" if n == 3 and M.all() else f"{n} masses" + (", some flavours without a term" if n else "")


def sum_():
    # a pair with scalar numbers of sum 0 (only the superpartners weigh it) adds index x (0 - 2 s) = - r
    print("2 A of the families, the gauginos and the light Higgs pair, in units of r, modulo 3; colour = a, weak = b")
    for (H, nu), v in sorted(anomaly().items()):
        print(f"  Higgs pair number {H} r ({['at m: protected', 'mass allowed in W', 'no mass even at m'][H]}); neutrinos: {nu}; (colour, weak) = {sorted(v)}", "-> d + u + 2 Q + 0 O = colour - A, D - T = weak - A")
    for n, k in (("SU(2)", 2), ("SU(3)", 3), ("SU(4)", 4), ("SU(5)", 5), ("SO(8), Sp(4)=3", 6), ("SO(10)", 8), ("E6", 12), ("E7", 18)):
        print("  pure hidden", n, "size", k, ": A =", -2 * k % 3, "r")


def asks(H, A, free, more=0):
    """residues (d + u + 2 Q, D - T) allowed: light pairs add - r x index; MORE = anomaly of colour above that of the other forces, in units of r"""
    v = {w for (h, nu), z in anomaly().items() if h == H and (free or nu == "three masses") for w in z}
    return {((a - A - more) % 3, (b - A) % 3) for a, b in v}


def string(y):
    return 5.27e17 * np.sqrt(4 * math.pi / y)


def forces(low, x0, rest=(0, 0)):
    """least miss for each content of LOW (matrix of slopes): brakes of size 5 and 6 with factor 1/100 to 5 (the values lower m by x^(e/6)), 1/alpha 9 to 30; eights ({name: (slopes, b of SU(8), scale of SU(4) or 1)}); rest = sum of ln(M / mass) over the heavy d and doublet pairs"""
    y, C_, f = (z.ravel() for z in np.meshgrid(np.arange(9, 30, .25), (5., 6.), (.01, .04, .2, 1., 5.), indexing="ij"))
    m = f * 1.1e18 * np.sqrt(y) * np.exp(-P2 * y / C_)
    k = m > 1e3
    y, C_, m = y[k], C_[k], m[k]
    T = np.log(string(y) / m)
    base = Z - np.outer(np.log(m / 91.19), plain(1)) / P2 - np.outer(T, SUSY) / P2 - y[:, None]
    base -= (rest[0] * SLOPE['d'] + rest[1] * SLOPE['D']) / P2
    load, b8, v = x0
    if load:
        T8 = np.minimum(T, P2 * y / b8)
        Tv = min(-math.log(v), 99)
        # below v the eights are 16 pairs of charge 1/2; above v SU(4) x SU(2)L x SU(2)R: hypercharge = 3/5 right + 2/5 colour
        base -= np.outer(T8, [load, 0, 0]) / P2
        if Tv:
            extra = np.array([.6 * 1 + .4 * -6 - 6.6 + .6 * 4 + .4 * 2, 0, -6 + 2 + 3])
            base -= np.outer(np.minimum(T, Tv), extra) / P2
    out = []
    for q in low:
        a = abs(base - np.outer(T, q) / P2).max(1)
        i = int(a.argmin())
        out.append((float(a[i]), float(y[i]), float(m[i]), int(C_[i])))
    return out


def shop(more="0"):
    more = int(more)
    U = [u for u in itertools.product(*[range(n + 1) for n in MOST]) if sum(u) <= 9]
    S = np.array([sum(n * SLOPE[k] for n, k in zip(u, KIND, strict=True)) for u in U])
    # the slope decides the miss: compute each different slope once
    key, inv = np.unique(np.round(S, 3), axis=0, return_inverse=True)
    inv = inv.ravel()
    print("contents", len(U), "different slopes", len(key))
    none, at_m, at_v = (0, 0, 1), (4.8, 19, 1), (4.8, 19, .2)
    print("check against the table of build-light25 (0.34, 0.33, 0.39): (d, D, Q) = (3, 0, 2), (4, 1, 2), (5, 2, 2) in the eights of SU(8), heavy rest 8 d and 11 D at M x^n, x = 0.37")
    for n in (0, 1, 1.5, 2, 3):
        print("   n", n, [tuple(round(v, 2) if i < 2 else f"{v:.0e}" for i, v in enumerate(forces([d * SLOPE["d"] + D * SLOPE["D"] + 2 * SLOPE["Q"]], at_m, (n * (11 - d), n * (11 - D)))[0][:3])) for d, D in ((3, 0), (4, 1), (5, 2))])
    for nm, e in (("no eights below the string", none), ("16 pairs of charge 1/2 in the eights of SU(8), b = 19", at_m), ("the same with SU(4) x SU(2) x SU(2) above 0.2 M", at_v)):
        for rest in ((0, 0), (8, 10), (16, 20)):
            r = forces(key, e, rest)
            ok = [i for i in range(len(U)) if r[inv[i]][0] < .5]
            print(f"\n== {nm}; heavy pairs {rest}: below 0.5: {len(ok)} of {len(U)}, by (d + u + 2 Q, D - T) mod 3:", dict(sorted(C(((U[i][0] + U[i][1] + 2 * U[i][2]) % 3, (U[i][4] - U[i][5]) % 3) for i in ok).items())))
            for lab, H, A, free in (("Higgs at m, A = 0 (SO(8)), neutrinos assumed", 0, 0, False), ("the same, neutrinos free", 0, 0, True), ("Higgs at m, any A, neutrinos assumed", 0, None, False)):
                al = [asks(H, a, free, more) for a in ((A,) if A is not None else (0, 1, 2))]
                fit = lambda u: any(((u[0] + u[1] + 2 * u[2]) % 3, (u[4] - u[5]) % 3) in z for z in al)    # noqa: B023
                g = sorted((i for i in ok if fit(U[i])), key=lambda i: (sum(U[i]), r[inv[i]][0]))
                print(f"  {lab}: {len(g)}, by chance {len(ok) * np.mean([fit(u) for u in U]):.1f}")
                for i in g[:6]:
                    q = r[inv[i]]
                    print("     ", {k: n for k, n in zip(KIND, U[i], strict=True) if n}, f"miss {q[0]:.2f}, 1/alpha {q[1]:.1f}, m {q[2]:.0e}, size {q[3]}")


def gap(eights="none"):
    """W has number 2, theta 1 (any order M); equal families, Higgs pair H, l_i + hu = 1 or a common number: 2 A2 - 2 A3 = H - 4 - 2 q, q = extra b2 - b3 of the light pairs"""
    if eights == "none":
        for M in range(3, 25):
            seen = {(-9 * a - 3 * l) % M for a in range(M) for l in range(M)}     # the part that quark and lepton numbers leave free
            print(f"  order {M}: quark and lepton numbers shift 2 A(weak) - 2 A(colour) by {len(seen)} of {M} values", "-> b2 - b3 = 2 modulo 3" if len(seen) < M else "-> b2 - b3 not fixed")
    U = [u for u in itertools.product(*[range(n + 1) for n in MOST]) if sum(u) <= 9]
    S = np.array([sum(n * SLOPE[k] for n, k in zip(u, KIND, strict=True)) for u in U])
    key = np.unique(np.round(S, 3), axis=0)
    q = np.round(key[:, 1] - key[:, 2]).astype(int)
    e = {"none": (0, 0, 1), "eights": (4.8, 19, 1), "four": (4.8, 19, .2)}[eights]
    for rest in ((0, 0), (8, 10), (16, 20)):
        r = np.array([z[0] for z in forces(key, e, rest)])
        print("eights", eights, "heavy pairs", rest, "| least miss for total b2 - b3:", {4 + int(k): round(float(r[q == k].min()), 2) for k in range(-4, 4)}, flush=True)


def tilt():
    """contents the rule of order three allows, no weak triplet or octet (level one has none): how much longer the heavy doublets must wait than the heavy triplets"""
    U = [u for u in itertools.product(*[range(n + 1) for n in MOST]) if sum(u) <= 9 and not u[5] + u[6] and (u[4] - u[5] - u[0] - u[1] - 2 * u[2]) % 3 == 1]
    S = np.array([sum(n * SLOPE[k] for n, k in zip(u, KIND, strict=True)) for u in U])
    for nm, e in (("hypercharge eights", (4.8, 19, 1)), ("the same, SU(4) above 0.2 M", (4.8, 19, .2))):
        for a in (0, 5, 10, 20):
            for b in (0, 10, 20, 30, 40):
                r = forces(S, e, (a, a + b))
                i = min(range(len(U)), key=lambda k: r[k][0])
                print(f"{nm}: sum of ln(M/mass) {a} for d, {a + b} for doublets: least miss {r[i][0]:.2f}", {k: n for k, n in zip(KIND, U[i], strict=True) if n}, f"m {r[i][2]:.0e} 1/alpha {r[i][1]:.0f}", "| contents below 0.5:", sum(q[0] < .5 for q in r))


def bridge():
    """a family field f joined through a new pair at m and a neutral b (value near m): its number shifts by (1 - b) r.  Which sums k_c (quarks: u, d count 1, Q counts 2) and k_l (lepton doublets) each content needs; A = 0 of SO(8)"""
    # check of the shift by trying all numbers: Q d' Hd in W, d' D at m (sum 0), D d b in W
    for b in range(3):
        v = {(q + d + hd) % 3 for q, hd, n in itertools.product(range(3), repeat=3) for d in range(3) if (q + n + hd) % 3 == 1 and (-n + d + b) % 3 == 1}
        print(f"  b = {b} r: Q d Hd sums to {v} r, so the number of d shifts by {[(x - 1) % 3 for x in v]} r")
    # triplets at m that are even under matter parity: does Q Q D bring Q L D'?
    for h in range(3):
        l = (2 - h) % 3
        r = {((2 * q + n) % 3 == 1, (q + l - n) % 3 == 1) for q in range(3) for n in range(3)}
        print(f"  hu = {h} r: (Q Q D allowed, Q L D' allowed) for even triplets at m: {sorted(r)}")
    U = [u for u in itertools.product(*[range(n + 1) for n in MOST]) if sum(u) <= 9 and not u[5] + u[6]]
    S = np.array([sum(n * SLOPE[k] for n, k in zip(u, KIND, strict=True)) for u in U])
    for nm, e in (("eights with hypercharge only", (4.8, 19, 1)), ("the same, SU(4) x SU(2) x SU(2) above 0.2 M", (4.8, 19, .2))):
        for rest in ((0, 0), (8, 10), (16, 20)):
            r = forces(S, e, rest)
            g = sorted((i for i in range(len(U)) if r[i][0] < .5), key=lambda i: r[i][0])
            print(f"== {nm}, heavy pairs {rest}: {len(g)} of {len(U)} contents below 0.5")
            for i in g:
                u = U[i]
                print("     ", {k: n for k, n in zip(KIND, u, strict=True) if n}, f"miss {r[i][0]:.2f}, 1/alpha {r[i][1]:.1f}, m {r[i][2]:.0e} | needs k_c = {(u[0] + u[1] + 2 * u[2]) % 3}, k_l = {(u[4] - 1) % 3}")


def decay():
    for h in range(3):                                            # r = 1, hu = h, hd = - h, 2 (l + h) = 1
        ok = collections.defaultdict(set)
        for q in range(3):
            l = (2 - h) % 3
            u, d, e = 1 - q - h, 1 - q + h, 1 - l + h
            for nm, v in (("u d d", u + 2 * d), ("Q L d", q + l + d), ("L L e", 2 * l + e), ("L Hu", l + h), ("Q Q Q L", 3 * q + l), ("u u d e", 2 * u + d + e), ("Hu Hd", 0)):
                ok[nm].add(v % 3 == 1)
        print(f"  hu = {h} r:", {k: "allowed" if v == {True} else "forbidden" if v == {False} else "depends" for k, v in ok.items()})


def turns():
    """which turns give W a number.  Block with Coxeter-type element: a field has number c x height(k) + b_i H_i; every change of picture must have number 0, so W gets minus the sum of c over the planes: the determinant of the turn in that block"""
    # (name, blocks: list of the phases of the planes that rotate together)
    for nm, blocks in (("(1,2,3)/6 on D4 + A2", [(1, 3), (2,)]), ("(1,1,2)/6 on E6", [(1, 1, -2)]), ("(1,1,2)/6 with the third plane apart", [(1, 1), (-2,)]), ("(1,2,3)/6 with three planes apart", [(1,), (2,), (3,)]), ("(1,1,2)/4 with the third plane apart", [(1.5, 1.5), (3,)])):
        d = [sum(b) / 6 % 1 for b in blocks]
        o = [next(n for n in range(1, 13) if abs(n * x - round(n * x)) < 1e-9) for x in d]
        print(f"  {nm}: determinant of each block {[round(x, 3) for x in d]}, orders of the number of W {o}", "-> b2 - b3 = 2 modulo 3" if any(n % 3 == 0 for n in o) else "-> no order three")
    # check on the lattices: c is a phase constant on the roots of one change of picture
    import build_turn123 as T
    for t, N, h in (("D4", 6, (1, 3)), ("A2", 3, (1,))):
        r, w = T.comp(t)[:2]
        ht = np.round(r @ w.sum(0)).astype(int)
        print(f"  {t}: roots of one change of picture by plane", [sum(ht % N == k) for k in h], "heights", [sorted(set(ht[ht % N == k].tolist())) for k in h])


if __name__ == "__main__":
    {"sum": sum_, "shop": shop, "gap": gap, "tilt": tilt, "bridge": bridge, "decay": decay, "turns": turns}[sys.argv[1]](*sys.argv[2:])
