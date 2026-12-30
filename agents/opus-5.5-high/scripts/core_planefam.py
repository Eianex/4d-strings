# ruff: noqa: E501
"""core-planefam: is 'three families = three inner planes' deduced on the road of two half turns?

  sums      a sign that depends quadratically on at most four binary labels adds to 0 or +-2^k:
            every quadratic sign on every affine subspace of F2^4 (exact)
  splits    the ways to write three as a sum of three such numbers
  planes    commuting half turns that keep a supercharge in D = 10 - 2n: classes, still planes, hand
  known     the published class of hep-th/0606144 (its eqs. 2.4 and 3.1-3.6): net number of 16s in each
            twisted class, random phases, fixed seed.  A check of the rule, not a search.
  exchange  the same class, only models that are unchanged when the three planes go round
  masses    first-order up masses with one Q and one u per class, and which mixings each class of values allows

Run: python agents/opus-5.5-high/scripts/core_planefam.py [part ...]     (about 20 seconds)
"""
import sys
from collections import Counter
from itertools import combinations, product

import numpy as np

NAMES = ["1", "S", "e1", "e2", "e3", "e4", "e5", "e6", "b1", "b2", "z1", "z2"]
IX = {n: i for i, n in enumerate(NAMES)}


def sums():
    pts = np.array(list(product((0, 1), repeat=4)))
    mono = [()] + [(i,) for i in range(4)] + list(combinations(range(4), 2))
    table = np.array([[int(all(p[i] for i in m)) for p in pts] for m in mono])      # 11 x 16
    coef = np.array(list(product((0, 1), repeat=len(mono))))
    signs = 1 - 2 * (coef @ table % 2)                                              # 2048 x 16
    spaces = set()
    for rows in product(range(16), repeat=4):                                       # up to four linear conditions
        for rhs in range(16):
            ok = [all(bin(r & q).count("1") % 2 == (rhs >> k & 1) for k, r in enumerate(rows)) for q in range(16)]
            if any(ok):
                spaces.add(tuple(ok))
    out = {}
    for s in spaces:
        out.setdefault(sum(s), set()).update(np.abs(signs @ np.array(s, int)).tolist())
    print("affine subspaces of F2^4:", len(spaces), " quadratic signs:", len(coef))
    print("size of the subspace -> absolute values of the sum:", {k: sorted(v) for k, v in sorted(out.items())})


def splits():
    val = [0] + [s * 2**k for k in range(5) for s in (1, -1)]
    good = sorted({tuple(sorted(c, reverse=True)) for c in product(val, repeat=3) if sum(c) == 3})
    print("three as a sum of three numbers 0, +-1, +-2, +-4, +-8, +-16:", good)
    print("  no class with net mirrors:", [c for c in good if min(c) >= 0])
    print("  every class with net families:", [c for c in good if min(c) > 0])
    print("  totals with every class positive:", sorted({sum(c) for c in product([2**k for k in range(5)], repeat=3)})[:8], "...")


def planes():
    for n in range(1, 5):
        cls = [s for k in range(2, n + 1, 2) for s in combinations(range(n), k)]    # sets of planes turned by a half
        pairs = [s for s in cls if len(s) == 2]
        hand = [(a, b) for a in [()] + cls for b in [()] + cls if set(a) | set(b) == set(range(n))]
        free = [a for a in cls if set(a) == set(range(n))]
        print(f"  D = {10 - 2 * n}: inner planes {n}, turned classes {len(cls)} (pairs of planes {len(pairs)}), still inner planes in each {sorted({n - len(s) for s in cls})}, "
              f"pairs of operations with no common still plane {len(hand)}, classes with nothing still {len(free)}")


def dots():
    """products a.b = left - right of the twelve basis vectors; real fermions count one half"""
    real = [f"{x}{i}" for x in ("chi", "y", "w", "yb", "wb") for i in range(1, 7)] + ["psi1", "psi2"]
    comp = [f"p{i}" for i in range(1, 6)] + ["n1", "n2", "n3"] + [f"f{i}" for i in range(1, 9)]
    names = real + comp
    weight = np.array([(-0.5 if x[1] == "b" else 0.5) if k < len(real) else -1.0 for k, x in enumerate(names)])
    v = {"1": set(names), "S": {"psi1", "psi2"} | {f"chi{i}" for i in range(1, 7)}}
    for i in range(1, 7):
        v[f"e{i}"] = {f"{x}{i}" for x in ("y", "w", "yb", "wb")}
    gauge = {f"p{i}" for i in range(1, 6)}
    v["b1"] = {f"{x}{i}" for x in ("chi", "y", "yb") for i in (3, 4, 5, 6)} | gauge | {"n1"}
    v["b2"] = {f"{x}{i}" for x in ("chi", "y", "yb") for i in (1, 2, 5, 6)} | gauge | {"n2"}
    v["z1"], v["z2"] = {f"f{i}" for i in range(1, 5)}, {f"f{i}" for i in range(5, 9)}
    m = np.array([[int(x in v[n]) for x in names] for n in NAMES])
    return m, weight, names


MAT, WEIGHT, FERMIONS = dots()
DELTA = np.array([1 if n in ("1", "S") else 0 for n in NAMES])                        # sign bit of spacetime fermions
SUM = np.zeros(12, int)


def vec(*names):
    c = SUM.copy()
    for n in names:
        c[IX[n]] ^= 1
    return c


B3 = vec(*NAMES) ^ vec()                                                              # 1 + S + b1 + b2 + sum e + z1 + z2


def dot(a, b):
    return int(round(float(((a @ MAT) % 2 * ((b @ MAT) % 2)) @ WEIGHT)))


def coeff(c, a, b):
    """bit of C(a|b) for all models; c[:, i, j] = bit of C(v_i|v_j)"""
    def base(i, x):                                                                   # C(v_i | x)
        return (c[:, i, :] @ x + DELTA[i] * (int(x.sum()) - 1)) % 2
    total = np.zeros(len(c), int)
    # C(a|b) = phase(a.b) C(b|a) and C(b|a) = delta_b^(n-1) prod C(b|v_i), C(b|v_i) = phase C(v_i|b)
    db = int(b @ DELTA) % 2
    for i in np.flatnonzero(a):
        e = np.eye(12, dtype=int)[i]
        total = total + base(i, b) + dot(e, b) // 2
    return (total + db * (int(a.sum()) - 1) + dot(a, b) // 2) % 2


def draw(rng, n):
    c = np.zeros((n, 12, 12), int)
    fixed = {("1", "1"): 1, ("1", "S"): 1, ("S", "S"): 1, ("S", "b1"): 1, ("S", "b2"): 1, ("S", "z1"): 1, ("S", "z2"): 1}
    fixed |= {("S", f"e{i}"): 1 for i in range(1, 7)}
    # c(b2|S) = +1 in the paper; C(S|b) = phase(S.b = 2) C(b|S) = -1
    for i in range(12):
        for j in range(i + 1, 12):
            bit = np.full(n, fixed[NAMES[i], NAMES[j]]) if (NAMES[i], NAMES[j]) in fixed else rng.integers(0, 2, n)
            c[:, i, j] = bit
            c[:, j, i] = (bit + dot(np.eye(12, dtype=int)[i], np.eye(12, dtype=int)[j]) // 2) % 2
    one = np.eye(12, dtype=int)[0]
    for i in range(12):                                                               # C(a|a) = exp(i pi (a.a + 1.1) / 4) C(a|1)
        e = np.eye(12, dtype=int)[i]
        c[:, i, i] = 1 if i < 2 else (c[:, i, 0] + (dot(e, e) + dot(one, one)) // 4) % 2
    return c


def rules():
    """the general phases must obey the same rules as the basis (random composite vectors)"""
    rng = np.random.default_rng(14402)
    c, one = draw(rng, 200), vec("1")
    bad = Counter()
    for _ in range(300):
        a, b, d = (rng.integers(0, 2, 12) for _ in range(3))
        if not (a.any() and b.any() and d.any() and (b ^ d).any()):
            continue
        assert dot(a, b) % 2 == 0 and dot(a, a) % 4 == 0
        bad["exchange"] += (coeff(c, a, b) != (coeff(c, b, a) + dot(a, b) // 2) % 2).sum()
        bad["sum"] += (coeff(c, a, b ^ d) != (coeff(c, a, b) + coeff(c, a, d) + int(a @ DELTA)) % 2).sum()
        bad["diagonal"] += (coeff(c, a, a) != (coeff(c, a, one) + (dot(a, a) + dot(one, one)) // 4) % 2).sum()
    print("1.1 =", dot(one, one), " violations of the three rules:", dict(bad))


CLASSES = {1: ("b1", (3, 4, 5, 6), ("e1", "e2")), 2: ("b2", (1, 2, 5, 6), ("e3", "e4")), 3: ("b3", (1, 2, 3, 4), ("e5", "e6"))}
PROBE = {1: ("b2", (5, 6)), 2: ("b1", (5, 6)), 3: ("b1", (3, 4))}


def numbers(c):
    """net number of 16s and total number of 16 + 16bar in the three classes, eqs. (3.1)-(3.3)"""
    net, tot = np.zeros((len(c), 3), int), np.zeros((len(c), 3), int)
    for k, (b, lab, rows) in CLASSES.items():
        start = (B3 if b == "b3" else vec(b)) ^ vec("S")
        for ell in product((0, 1), repeat=4):
            sector = start.copy()
            for i, x in zip(lab, ell, strict=True):
                if x:
                    sector ^= vec(f"e{i}")
            keep = np.ones(len(c), bool)
            for r in rows + ("z1", "z2"):
                keep &= coeff(c, vec(r), sector) == 1
            probe = vec(PROBE[k][0])
            for i in PROBE[k][1]:
                if not ell[lab.index(i)]:
                    probe ^= vec(f"e{i}")
            hand = 1 - 2 * ((1 + coeff(c, probe, sector)) % 2)
            net[:, k - 1] += keep * hand
            tot[:, k - 1] += keep
    return net, tot


def show(net, tot, label):
    n = np.abs(net.sum(1))
    print(f"{label}: models {len(net)}")
    print("  values of one class:", dict(sorted(Counter(np.abs(net).ravel().tolist()).items())))
    share = Counter(n.tolist())
    print("  |net number| -> per cent:", {k: round(100 * v / len(n), 3) for k, v in sorted(share.items())})
    three = net[n == 3] * np.sign(net[n == 3].sum(1))[:, None]
    split = Counter(tuple(sorted(x, reverse=True)) for x in three.tolist())
    print("  how three is made, per cent of the threes:", {k: round(100 * v / max(1, len(three)), 2) for k, v in split.most_common()})
    if len(three):
        clean = (tot[n == 3] == np.abs(net[n == 3])).all(1)
        print("  of them with no 16bar at all:", dict(Counter(tuple(sorted(x, reverse=True)) for x in three[clean].tolist()).most_common()))
    pos = (net > 0).all(1) | (net < 0).all(1)
    print("  all three classes with the same hand: per cent", round(100 * pos.mean(), 3), " totals:", dict(sorted(Counter(n[pos].tolist()).items())))


def known(size=200000):
    rng, nets, tots = np.random.default_rng(14400), [], []
    for _ in range(size // 50000):
        a, b = numbers(draw(rng, 50000))
        nets.append(a)
        tots.append(b)
    show(np.concatenate(nets), np.concatenate(tots), "published class, random phases")


def exchange(size=1000000):
    """impose C(v|w) = C(sv|sw) with s: plane 1 -> 2 -> 3 -> 1"""
    image = {"1": vec("1"), "S": vec("S"), "z1": vec("z1"), "z2": vec("z2"), "b1": vec("b2"), "b2": B3,
             "e1": vec("e3"), "e2": vec("e4"), "e3": vec("e5"), "e4": vec("e6"), "e5": vec("e1"), "e6": vec("e2")}
    rng, nets, tots = np.random.default_rng(14401), [], []
    es = [f"e{i}" for i in range(1, 7)]
    for _ in range(size // 100000):
        c = draw(rng, 100000)
        for x, y in [(a, b) for a, b in combinations(es, 2)] + [(a, z) for a in es for z in ("z1", "z2")] + [(a, "1") for a in es]:
            i, j = IX[x], IX[y]                                                       # copy the bit of the first member of each orbit
            orbit, p = [], (i, j)
            for _ in range(3):
                orbit.append(p)
                p = tuple(int(np.flatnonzero(image[NAMES[q]])[0]) for q in p)
            first = min(tuple(sorted(o)) for o in orbit)
            c[:, i, j] = c[:, j, i] = c[:, first[0], first[1]]
        for i in range(2, 8):
            c[:, i, i] = (c[:, i, 0] + 1) % 2                                         # e.e = 0, 1.1 = -12
        for a in range(1, 7):                                                         # (e|b1) fixes (se|b2)
            i, j = IX[f"e{a}"], IX[f"e{(a + 1) % 6 + 1}"]
            c[:, j, IX["b2"]] = c[:, IX["b2"], j] = c[:, i, IX["b1"]]
        for z in ("z1", "z2"):
            c[:, IX[z], IX["b2"]] = c[:, IX["b2"], IX[z]] = c[:, IX[z], IX["b1"]]
        good = np.ones(len(c), bool)
        for x, y in combinations(NAMES, 2):
            live = np.flatnonzero(good)
            good[live] = coeff(c[live], vec(x), vec(y)) == coeff(c[live], image[x], image[y])
        a, b = numbers(c[good])
        nets.append(a)
        tots.append(b)
    net, tot = np.concatenate(nets), np.concatenate(tots)
    assert (net[:, 0] == net[:, 1]).all() and (net[:, 1] == net[:, 2]).all()
    show(net, tot, "models unchanged when the planes go round")


def masses():
    print("  Higgs = c1 U1 + c2 U2 + c3 U3 (one unturned field per plane): up masses in units of the gauge coupling = |c1|, |c2|, |c3|")
    w = np.exp(2j * np.pi / 3)
    for name, c in (("one plane", (1, 0, 0)), ("equal", (1, 1, 1)), ("equal, going round with a phase", (1, w, w * w))):
        c = np.array(c) / np.linalg.norm(c)
        print(f"    {name:32s}", np.round(np.linalg.svd(np.diag(c))[1], 4).tolist())
    label = {1: (0, 1), 2: (1, 0), 3: (1, 1)}                                         # class of each turned sector in Z2 x Z2
    for on in [()] + [s for k in (1, 2, 3) for s in combinations((1, 2, 3), k)]:
        have = {(0, 0)}
        for _ in range(3):
            have |= {tuple((a + b) % 2 for a, b in zip(h, label[x], strict=True)) for h in have for x in on}
        for name, fam in (("1 + 1 + 1", (1, 2, 3)), ("2 + 1", (3, 3, 2))):
            cells = [[int(tuple((a + b) % 2 for a, b in zip(label[f], label[g], strict=True)) in have) for g in fam] for f in fam]
            print(f"    values on in turned classes {on!s:10s} families {name:10s} allowed entries of the mass matrix {cells}")


PARTS = (sums, splits, planes, rules, known, exchange, masses)
if __name__ == "__main__":
    for f in PARTS:
        if len(sys.argv) == 1 or f.__name__ in sys.argv[1:]:
            print(f"\n== {f.__name__} ==")
            f()
