# ruff: noqa: E501, E741
"""CORE-24: does one observed fact, 'quark and antiquark of equal handedness differ', give both D = 4 and the 3?

  core_join.py hands    lemma on the four inner spinor phases of a turn (exact, integers)
  core_join.py cost     lowest energy of a quark doublet in the forces that can hold it (exact fractions)
  core_join.py kac      the nine E8 elements that leave no U(1): which allow a class different from its opposite
  core_join.py four     one operation of order 4: SO(10) x SU(4) in both E8, turn (1,1,2)/4 on D6
  core_join.py eight    one operation of order 8: colour and weak force separate, turn (1,2,3)/8 on D6

'four' and 'eight' are complete strings on a lattice with shifts (the method of core_check.py, whose E8 helpers are used):
    momenta (E8, E8, D6* | D6* ; SO(8) spinor), both D6* in the same class, G = (V1, V2, 0 | u ; v),
    sector k: P = p + kG,  P.G - k G^2/2 whole (left minus right),  P_L^2 = 2,  y^2 + r^2 = 1.
u is the shift of D6 conjugate to the turn: same energy and the same eigenvalues on the vector of SO(12).
"""

import itertools
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np

sys.argv, ARGS = sys.argv[:1], sys.argv[1:]
from core_check import DUAL8, E8N, E8V, HIGH, components, shell, simple_of, spinors  # noqa: E402

MARKS = np.round(HIGH @ DUAL8.T).astype(int)
ROOTS = E8V[abs(E8N - 2) < 1e-9]


# ---------- the right side ----------
def phases(t, n):
    """Phases, in units 1/(2n), of the four inner spinor weights that go with helicity +1/2."""
    a, b, c = t
    return Counter(x % (2 * n) for x in (a + b + c, a - b - c, -a + b - c, -a - b + c))


def hands():
    bad = tot = 0
    for n in range(2, 13):
        for t in itertools.product(range(2 * n), repeat=3):  # angles up to two full turns: spinors included
            p = phases(t, n)
            same = p == Counter({(-x) % (2 * n): m for x, m in p.items()})
            tot += 1
            bad += same != any(x % n == 0 for x in t)
    print(f"angles in steps 1/2 ... 1/12: {tot} triples; 'both hands have the same phases' = 'one inner plane is still': {bad} exceptions")
    for order in range(1, 7):  # sets of four phases with product 1 and different from their opposites
        out = set()
        for p in itertools.combinations_with_replacement(range(order), 4):
            if sum(p) % order == 0 and np.gcd.reduce([order, *p]) == 1:
                q = tuple(sorted(-x % order for x in p))
                if q != p:
                    out.add(min(p, q))
        print(f"order {order} on the spinors: {len(out)} sets", sorted(out))


# ---------- where a quark doublet can live ----------
def cost():
    print("energy of the class of the quark doublet, level 1 (Casimir / (1 + dual Coxeter number))")
    su = lambda n: Fr(n - 1, 2 * n)  # noqa: E731
    rows = [(f"SU({n}) x SU(2)", n, su(n) + Fr(1, 4)) for n in (2, 3, 4, 5, 6)]
    rows += [("SU(5), the 10", 4, Fr(3, 5)), ("SO(10), the 16", 5, Fr(5, 8)), ("E6, the 27", 6, Fr(2, 3))]
    for name, r, h in rows:
        print(f"  {name:18s} rank {r}  energy {h} = {float(h):.4f}" + ("   class equal to its opposite" if name == "SU(2) x SU(2)" else ""))


def zeros(s):
    """Roots left by the element with Kac labels s (first the extended node)."""
    v = np.array(s[1:]) @ DUAL8 / (s[0] + np.array(s[1:]) @ MARKS)
    x = ROOTS @ v
    return v, ROOTS[abs(x - np.round(x)) < 1e-6]


def kac():
    print("order m, forces, is k = 1 different from -1 modulo m, own SU(3), own SU(2)")
    marks = [1, *MARKS]
    for i, m in enumerate(marks):
        s = [0] * 9
        s[i] = 1
        _, r = zeros(s)
        c = components(r)
        print(f"  {m}  {' x '.join(c):22s} {'yes' if m > 2 else 'no ':3s}  {'yes' if 'SU(3)' in c else 'no ':3s}  {'yes' if 'SU(2)' in c else 'no'}")


# ---------- complete strings ----------
def d6():
    out = {0: [], 1: [], 2: [], 3: []}
    for x in itertools.product(range(-3, 4), repeat=6):
        out[sum(x) % 2].append(x)
    for x in itertools.product((-2.5, -1.5, -0.5, 0.5, 1.5, 2.5), repeat=6):
        out[2 + int(round(sum(x) + 3)) % 2].append(x)
    return {c: np.array(v, float) for c, v in out.items()}


D6 = d6()
LEFT6 = {c: v[(v**2).sum(1) <= 2 + 1e-9] for c, v in D6.items()}


def string(V1, V2, u, v, order):
    G2 = V1 @ V1 + V2 @ V2 - u @ u - v @ v
    if abs(order * G2 / 2 - round(order * G2 / 2)) > 1e-6:
        return None
    gauge, minus, plus, sector = [], Counter(), Counter(), Counter()
    for k in range(order):
        A, B = shell(E8V, k * V1), shell(E8V, k * V2)
        cl = np.concatenate([np.full(len(LEFT6[c]), c) for c in LEFT6])
        z = np.concatenate([LEFT6[c] for c in LEFT6])
        zn = (z**2).sum(1)
        left = []
        ph1, ph2 = A[0] @ V1, B[0] @ V2
        by = {}
        for j, x in enumerate(np.round(B[1], 5)):
            by.setdefault(x, []).append(j)
        for i, a in enumerate(A[1]):
            for zz in sorted(set(np.round(zn, 5))):
                js = [j for x, q in by.items() if abs(a + x + zz - 2) < 1e-4 for j in q]
                if js:
                    ms = np.where(abs(zn - zz) < 1e-4)[0]
                    left += [(i, j, m) for j in js for m in ms]
        table = {}
        for i, j, m in left:
            table.setdefault((cl[m], round(24 * order * (ph1[i] + ph2[j])) % (24 * order)), []).append((i, j, m))
        for r in spinors(k * v):
            for c, y0 in D6.items():
                sh = k * u - np.round(k * u)
                back = np.round(k * u)
                y = y0 + sh  # same class up to the class of the integer vector
                cc = c if round(back.sum()) % 2 == 0 else {0: 1, 1: 0, 2: 3, 3: 2}[c]
                for w in y[abs((y**2).sum(1) + r @ r - 1) < 1e-6]:
                    need = round(24 * order * (w @ u + r @ v + k * G2 / 2)) % (24 * order)
                    zero = abs(w).max() < 1e-6 and abs(r[1:] - r[1]).max() < 1e-6 and k == 0
                    for i, j, m in table.get((cc, need), ()):
                        p = tuple(np.round(np.concatenate([A[0][i], B[0][j], z[m]]), 8) + 0.0)
                        if zero:
                            if r[0] > 0:
                                gauge.append(p)
                        elif r[0] < 0:
                            minus[p] += 1
                            sector[k] += 1
                        else:
                            plus[p] += 1
    assert minus == Counter({tuple(-x + 0.0 for x in p): n for p, n in plus.items()}), "CPT"
    assert len(gauge) == len(set(gauge)), "more than one supersymmetry"
    return np.array(sorted(gauge)), minus, dict(sector)


def tachyon(u, v, order):
    """Lowest right energy below zero in any sector (vector and scalar class with the usual sign); None if there is none."""
    worst = None
    vec = np.array([x for x in itertools.product(range(-3, 4), repeat=4) if sum(x) % 2], float)
    for k in range(order):
        sh = k * v - np.round(k * v)
        odd = round(np.round(k * v).sum()) % 2
        r = vec if not odd else np.array([x for x in itertools.product(range(-3, 4), repeat=4) if sum(x) % 2 == 0], float)
        r = r + sh
        for y0 in D6.values():
            y = y0 + k * u - np.round(k * u)
            yn, rn = (y**2).sum(1), (r**2).sum(1)
            for i in np.where(yn < 1 - 1e-6)[0]:
                for j in np.where(yn[i] + rn < 1 - 1e-6)[0]:
                    e = (yn[i] + rn[j] - 1) / 2
                    worst = min(worst or 0, e)
    return worst


def anomaly(roots, fields):
    """Cubic sum along random directions x against (a.x) x^2: the only form one B field can cancel."""
    P = np.array(list(fields))
    m = np.array(list(fields.values()), float)
    rng = np.random.default_rng(24)
    X = rng.normal(size=(60, P.shape[1]))
    cub = ((P @ X.T) ** 3 * m[:, None]).sum(0)
    lin = X * (X**2).sum(1)[:, None]
    a, *_ = np.linalg.lstsq(lin, cub, rcond=None)
    trace = (P * m[:, None]).sum(0)
    return abs(cub - lin @ a).max() / abs(P @ X.T).max() ** 3, a, trace


def factors(roots):
    s = simple_of(roots)
    left, out = set(range(len(s))), []
    while left:
        comp, stack = set(), [left.pop()]
        while stack:
            i = stack.pop()
            comp.add(i)
            for j in list(left):
                if abs(s[i] @ s[j]) > 0.5:
                    left.discard(j)
                    stack.append(j)
        out.append(s[sorted(comp)])
    return out


def show(res):
    roots, fields, sector = res
    f = factors(roots)
    print("  forces:", " x ".join(components(roots)), f"x U(1)^{22 - len(simple_of(roots))}")
    net = Counter({p: max(0, n - fields.get(tuple(-x + 0.0 for x in p), 0)) for p, n in fields.items()})
    print(f"  left-handed fields {sum(fields.values())}, without an opposite {sum(net.values())}; by sector {sector}")
    e, a, tr = anomaly(roots, fields)
    print(f"  cubic anomaly not of the one-B-field form: {e:.1e}; ratio trace/(3 a) where a is not zero: "
          + (", ".join(sorted({f"{t / (3 * x):.4f}" for t, x in zip(tr, a, strict=False) if abs(x) > 1e-6})) or "a = 0"))
    return f, net


def orbit(b, lab):
    """Number of weights of a minuscule representation: the Weyl orbit of its highest weight."""
    car = np.round(b @ b.T).astype(int)
    got, new = {lab}, {lab}
    while new:
        new = {tuple(int(x) for x in np.array(w) - w[i] * car[i]) for w in new for i in range(len(b)) if w[i]} - got
        got |= new
    return len(got), min(got) if tuple(-x for x in min(got)) not in got else None


def content(f, fields):
    """Fields by representation; a bar marks the one of each pair whose highest node comes second."""
    order = sorted(range(len(f)), key=lambda i: (-len(f[i]), i))
    order = [i for i in order if abs(f[i][:, 16:]).max() < 1e-6]
    c = dims([f[i] for i in order], fields)
    out = Counter()
    for lab, m in c.items():
        word = []
        for i, l in zip(order, lab, strict=True):
            n, low = orbit(f[i], l)
            opp = tuple(-x for x in low) if low else l  # highest weight of the opposite
            word.append(f"{n}" + ("*" if opp < l else ""))
        out["(" + ", ".join(word) + ")"] += m
    print("  each SU(n) or SO(n):", " x ".join(components_of(f[i]) for i in order))
    return out


def dims(base, fields):
    """Net number of left-handed fields by highest weight of the factors in base, copies = states of the rest."""
    c = Counter()
    for p, m in fields.items():
        lab = [tuple(np.round(b @ np.array(p)).astype(int)) for b in base]
        if all(min(x) >= 0 for x in lab):
            c[tuple(tuple(int(x) for x in a) for a in lab)] += m
    return c


def four():
    V = np.array([0.5, 0.5, 0.5, 0, 0, 0, 0, 0])
    u = np.array([1, 1, 2, 2, 0, 0]) / 4
    v = np.array([0, 1, 1, -2]) / 4
    print("g of order 4, no left turn; one E8 leaves", " x ".join(components(ROOTS[abs(ROOTS @ V - np.round(ROOTS @ V)) < 1e-6])))
    for k in range(1, 3):
        print(f"  left vacuum of g^{k}: {-1 + 2 * shell(E8V, k * V)[1].min() / 2:+.4f}")
    res = string(V, V, u, v, 4)
    f, net = show(res)
    print("  lowest right energy below zero, before any projection:", tachyon(u, v, 4))
    for w, m in sorted(content(f, res[1]).items()):
        print(f"    {m} {w}")
    for t in [b for b in f if len(b) == 5]:
        c = Counter()
        for lab, m in dims([t], res[1]).items():
            n, low = orbit(t, lab[0])
            if n == 16:
                c[lab[0]] += m
        print("  net number of 16 of one SO(10):", max(c.values()) - (sum(c.values()) - max(c.values())))


def components_of(b):
    """Name of one simple factor from its simple roots."""
    r = ROOTSOF(b)
    return components(r)[0]


def ROOTSOF(b):
    got = {tuple(np.round(x, 6) + 0.0) for x in b} | {tuple(np.round(-x, 6) + 0.0) for x in b}
    while True:
        new = set()
        for x in got:
            for s in b:
                y = np.array(x) - round(float(np.array(x) @ s)) * s
                t = tuple(np.round(y, 6) + 0.0)
                if t not in got:
                    new.add(t)
        if not new:
            return np.array(sorted(got))
        got |= new


def kac_list(order):
    out = []
    marks = [1, *MARKS]

    def rec(i, rest, s):
        if i == 9:
            if rest == 0 and np.gcd.reduce(s) == 1:
                out.append(tuple(s))
            return
        for x in range(rest // marks[i] + 1):
            rec(i + 1, rest - x * marks[i], [*s, x])

    rec(0, order, [])
    return out


def eight():
    u = np.array([1, 2, 3, 2, 4, 0]) / 8
    v = np.array([0, 1, 2, -3]) / 8
    first = []
    for s in kac_list(8):
        w, r = zeros(s)
        c = components(r) if len(r) else []
        if "SU(3)" in c and "SU(2)" in c:
            first.append((s, w, c))
    print("elements of order 8 of one E8 with SU(3) and SU(2) as separate forces:", len(first))
    for s, _, c in first:
        print("   labels", s, " x ".join(c))
    second = [(s, *zeros(s)) for o in (1, 2, 4, 8) for s in kac_list(o)]
    done = 0
    for s, w, c in first:
        for s2, w2, _ in second:
            g2 = w @ w + w2 @ w2 - u @ u - v @ v
            if abs(4 * g2 - round(4 * g2)) > 1e-6:
                continue
            res = string(w, w2, u, v, 8)
            f = factors(res[0])
            inside = lambda b: abs(b[:, 8:]).max() < 1e-6  # noqa: E731
            three = [b for b in f if len(b) == 2 and inside(b)]
            two = [b for b in f if len(b) == 1 and inside(b)]
            if not three or not two:
                continue
            c = dims([three[0], two[0]], res[1])
            q = c[((1, 0), (1,))] - c[((0, 1), (1,))]
            if q == 0:
                continue
            done += 1
            if done > 1:
                continue
            print("first pair that works: labels", s, "and", s2)
            for k in range(1, 5):
                e = shell(E8V, k * w)[1].min() + shell(E8V, k * w2)[1].min()
                print(f"  left vacuum of g^{k}: {-1 + e / 2:+.4f}")
            show(res)
            print("  under colour x weak:", {str(a): m for a, m in sorted(c.items()) if sum(map(sum, a))})
            print("  net quark doublets, colour in one hand minus the other:", q)
    print("pairs with level matching, both forces separate and a net number of quark doublets:", done)


if __name__ == "__main__":
    for name in ARGS or ["hands", "cost", "kac", "four", "eight"]:
        print(f"== {name}")
        globals()[name]()
