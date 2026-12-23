r"""Level-2 colour and weak force with a right twist Z6-I: a feasibility test (task next-class).

Left: N(E6^4) with blocks 0 and 1 exchanged, block 2 fixed and block 3 turned by the diagram
automorphism of E6 (the tetracode asks for that sign). It is an involution with eight signs -1.
Right: E6 with the class Phi3 Phi6^2, right angles (1/6, 1/6, 1/3): no right eigenvalue is -1.
K = N ∩ F is an A2 of roots in block 2 (case A) or in block 3 (case B). The rest of the order-6
twist is a shift h = m/6 with m in the invariant lattice I (rank 14).
For contrast `orbifold(..., "Z6-II")` takes the class A5 x A1, angles (1/6, 1/3, 1/2).

Level matching: 3 h^2 integer (the lattice part has 8/16 - 1 = -1/2). The gauge roots of the
exchanged blocks are the alpha with 2 alpha.u integer, h = (u, u; ...): they depend on 6u mod 3.
`f_vectors`   F in I, F^2 = 4, F = (w, w; a; 0) with w a weight of the 27 and a^2 = 4/3: the vectors
              that give k_Y/k_2 = 5/3 at levels (2, 2, 10/3) and standard charges if F.h is integer.
`readings`    net SU(3) x SU(2) x U(1)_Y content for each (colour, weak, F).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CASE N_SHIFTS SEED [--save]
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import niemeier_e6 as ne
from strings4d.front_b19 import GeneralGluedModel
from strings4d.front_b25 import TWISTS, anomaly_free
from strings4d.leech import _int_row_reduce

OUT = Path(__file__).resolve().parents[1] / "data" / "e6_next_class.json"
C = ne.E6_CARTAN
ROOTS = np.array(ne.roots_e6(), int)
RIGHT = {"Z6-I": "C3C6C6", "Z6-II": "A5xA1"}
HALF = Fr(1, 2)


def flip():
    p = [5, 1, 4, 3, 2, 0]                               # nodes 1-6, 3-5 of the diagram
    return sp.Matrix(6, 6, lambda i, j: int(j == p[i]))


def model(case, kind="Z6-I"):
    w = sp.zeros(24, 24)
    w[:6, 6:12] = w[6:12, :6] = w[12:18, 12:18] = sp.eye(6)
    w[18:, 18:] = flip()
    u, v = sp.zeros(1, 24), sp.zeros(1, 24)
    at = 12 if case == "A" else 18
    u[at + 1], v[at + 3] = 1, 1                          # nodes 2 and 4: an A2 fixed by the flip
    m = GeneralGluedModel(ne.niemeier_e6_basis(), ne.LEFT_FORM, w, u, v, C,
                          ne.weyl_class(RIGHT[kind]))
    assert m.is_even_unimodular() and m.preserved()
    g3 = m.coords * m.action(3) * m.form * m.coords.T
    assert all(g3[i, i] % 2 == 0 for i in range(28))     # no doubling of the order
    return m


def orbifold(m, h, kind="Z6-I"):
    """h: ambient shift (24 left root coordinates)."""
    ang, v = TWISTS[kind]
    fl, fr = sp.diag(m.form[:24, :24], sp.zeros(6)), sp.diag(sp.zeros(24), -m.form[24:, 24:])
    amb = sp.Matrix([list(h) + [0] * 6])
    co = amb * m.form * m.coords.T * m.gram.inv()
    assert (co * m.coords - amb).is_zero_matrix
    o = fa.Orbifold(6, m.coords * fl * m.coords.T, m.coords * fr * m.coords.T,
                    m.action_in_basis(1), list(co), [HALF] * 4, ang, v, name=kind)
    o.base = o.I.basis * m.coords                        # ambient basis of I
    return o


# ------------------------------------------------------------------ readings

class Reading:
    """Charges, roots and net chirality of a spectrum, in ambient left coordinates."""

    def __init__(self, orb, spec):
        self.gi = np.array(orb.I.G.tolist(), float)
        self.gi = np.linalg.inv(self.gi)
        self.roots = [np.array([float(x) for x in c]) for (c, _), n in
                      fa.gauge_bosons(spec).get(0, {}).items() if any(c)]
        self.twisted_vectors = sum(sum(v.values()) for k, v in fa.gauge_bosons(spec).items() if k)
        self.base = np.array(orb.base.tolist(), float)[:, :24]
        net, left, all_ = Counter(), defaultdict(Counter), Counter()
        for k, st in spec.items():
            for (c, r, _), n in st.items():
                if abs(r[0]) == HALF:
                    s = 1 if r[0] == -HALF else -1
                    net[c] += s * n
                    if s > 0:
                        all_[c] += n
                        left[c][min(k, 6 - k)] += n
        self.net = {c: n for c, n in net.items() if n > 0}
        self.left, self.all = left, all_

    def dot(self, a, b):
        return a @ self.gi @ b

    def components(self):
        """[(type, level, simple-root span as list of roots)] of the root system."""
        r, left, out = self.roots, set(range(len(self.roots))), []
        while left:
            grp = [left.pop()]
            for i in grp:
                near = {j for j in left if abs(self.dot(r[i], r[j])) > 1e-6}
                left -= near
                grp += near
            x = np.array([r[i] for i in grp])
            rank = np.linalg.matrix_rank(x, tol=1e-6)
            top = max(self.dot(y, y) for y in x)
            out.append((rank, len(grp), round(2 / top), x))
        return sorted(out, key=lambda t: t[:3])


def name(rank, n):
    for kind, f in (("A", rank * (rank + 1)), ("D", 2 * rank * (rank - 1)), ("B/C", 2 * rank**2)):
        if n == f and not (kind == "D" and rank < 4):
            return f"{kind}{rank}"
    return {(6, 72): "E6", (4, 48): "F4", (2, 12): "G2"}.get((rank, n), f"?{rank},{n}")


def summary(rd):
    return " x ".join(f"{name(a, b)}_{k}" for a, b, k, _ in rd.components())


def f_vectors(m):
    """The F of the docstring, in ambient coordinates; the glue decides the relative classes."""
    inv = np.array((m.form * m.coords.T * m.gram.inv()).tolist(), float)
    w27 = weights27()
    a = [x for s in (1, -1) for x in (s * y for y in w27)]
    out = []
    g = np.array(C.tolist(), float)
    k = np.array(m.ku.tolist() + m.kw.tolist(), float)[:, 12:18]
    a = [x for x in a if np.abs(k @ g @ x).max() < 1e-9]
    for w in w27:
        for x in a:
            f = np.r_[w, w, x, np.zeros(12)]
            c = f @ inv
            if np.abs(c - np.round(c)).max() < 1e-6:
                out.append(f[:24])
    assert out
    return np.array(out)


def weights27():
    w = np.array([float(x) for x in ne.OMEGA1])
    g, seen, todo = np.array(C.tolist(), float), [w], [w]
    while todo:
        x = todo.pop()
        for i in range(6):
            y = x - (x @ g[i]) * np.eye(6)[i]
            if not any(np.allclose(y, z) for z in seen):
                seen.append(y)
                todo.append(y)
    assert len(seen) == 27
    return seen


FAMILY = {(0, 1, 1, 1): 1, (1, 0, 0, -4): 1, (1, 0, 0, 2): 1, (0, 0, 1, -3): 1, (0, 0, 0, 6): 1}


def simple_pair(x, dot):
    """Two roots of an A2 with product -1/2 of their norm."""
    return next((a, b) for a in x for b in x if abs(dot(a, b) / dot(a, a) + .5) < 1e-6)


def adjoints(rd):
    """Chiral multiplets with the charge of a root of each factor, per sector pair (gaugino out)."""
    out = []
    for rank, n, k, x in rd.components():
        key = tuple(Fr(round(float(t) * 36), 36) for t in x[0])
        c = Counter({s: v for s, v in rd.left[key].items() if v})
        c[0] -= 1
        out.append((f"{name(rank, n)}_{k}", {s: v for s, v in sorted(c.items()) if v}))
    return out


def cubic(rd):
    """Largest cubic anomaly among the nonabelian Cartans (a random direction of their span)."""
    x = np.vstack([c[3] for c in rd.components()])
    v = np.random.default_rng(1).normal(size=len(x)) @ x
    q = np.array([[float(t) for t in c] for c in rd.all]) @ rd.gi @ v
    return abs(np.array(list(rd.all.values())) @ q**3) / max(np.abs(q).max() ** 3, 1e-9)


def readings(rd, fs, h, form):
    """[(weak kind, chiral content, vector-like pairs)] over colour, weak SU(2) and F; without
    repetition. Content: {(Dynkin labels of colour, 2 T, 6 Y): number of multiplets}, net."""
    good = [y for f in fs if abs(f @ form @ h - round(f @ form @ h)) < 1e-9
            and np.abs((y := rd.base @ form @ f) @ rd.gi @ rd.base - f).max() < 1e-6
            and np.abs((c := rd.gi @ y) - np.round(c)).max() < 1e-6]             # F in I
    comp = [c for c in rd.components() if c[2] == 2]
    q = np.array([[float(x) for x in c] for c in rd.all])
    n = np.array([rd.all[c] for c in rd.all])
    out = {}
    for c, w in itertools.permutations(comp, 2):
        if c[:2] != (2, 6) or w[:2] not in ((1, 2), (2, 6)):
            continue
        a, b = simple_pair(c[3], rd.dot)
        for r in w[3]:
            for f in good:
                if [round(rd.dot(f, s), 6) for s in (a, b, r)] != [1, 0, 1]:
                    continue
                ax = np.array([a, b, r])
                y = f - np.linalg.solve(ax @ rd.gi @ ax.T, ax @ rd.gi @ f) @ ax
                assert abs(rd.dot(y, y) - 5 / 3) < 1e-6
                lab = np.round(2 * q @ rd.gi @ ax.T).astype(int)
                six = np.round(6 * q @ rd.gi @ y, 4)
                num = multiplets(lab, six, n)
                net = {k: v - num.get(bar(k), 0) for k, v in num.items()}
                chi = {k: v for k, v in net.items() if v > 0}
                vec = {k: min(v, num.get(bar(k), 0)) // (2 if k == bar(k) else 1)
                       for k, v in num.items() if k >= bar(k)}
                key = (f"A{w[0]}", tuple(sorted(chi.items())))
                out.setdefault(key, [0, {str(k): v for k, v in sorted(vec.items()) if v}])[0] += 1
    return len(good), out


def bar(k):
    return (k[1], k[0], k[2], -k[3])


def multiplets(lab, six, n):
    """Left-handed multiplets by highest weight, from the weights (all Weyl fermions)."""
    w = Counter()
    for (x, y, z), s, k in zip(lab, six, n, strict=True):
        w[int(x), int(y), int(z), float(s)] += int(k)
    lower = {(0, 0): [], (1, 0): [], (0, 1): [], (2, 0): [(0, 1, 1)], (0, 2): [(1, 0, 1)],
             (1, 1): [(0, 0, 2)]}
    out = {}
    for s in {k[3] for k in w}:
        for c in ((1, 1), (2, 0), (0, 2), (1, 0), (0, 1), (0, 0)):
            for z in (3, 2, 1, 0):
                k = w[(*c, z, s)]
                if not k:
                    continue
                assert k > 0, (c, z, s, k)
                out[(*c, z, int(s) if s == int(s) else s)] = k
                w[(*c, z, s)] = 0
                for zz in range(z - 2, -1, -2):
                    w[(*c, zz, s)] -= k
                for x, y, t in lower[c]:
                    for zz in range(z, -1, -2):
                        w[(x, y, zz, s)] -= k * t
    return out


# ------------------------------------------------------------------ shifts

def lattice_i(m, kind):
    """Integer basis (ambient, 24 coordinates) of I and its Gram."""
    o = orbifold(m, [0] * 24, kind)
    b = np.array(o.base.tolist(), float)[:, :24]
    return b, b @ np.array(m.form[:24, :24].tolist(), float) @ b.T


def shifts(b, g, rng, pick):
    """Random level-matched shifts h with 18 gauge roots (A2^3) in the exchanged blocks."""
    met = np.array(C.tolist(), float)
    while True:
        c = rng.integers(0, 6, (2000, len(b)))
        c = c[np.round(np.einsum("ni,ij,nj->n", c, g, c)) % 12 == 0]
        for x in c @ b / 6:
            al = ROOTS @ met @ x[:6] * 2
            if (np.abs(al - np.round(al)) < 1e-9).sum() == 18 and pick(x):
                yield x


class Quotient:
    """The model m divided by the order-2 gauge shift delta (in I/2, delta^2 even): the same twist
    on the even unimodular lattice Gamma_0 + (Gamma_0 + delta), Gamma_0 = {p.delta integer}."""

    def __init__(self, m, delta):
        amb = sp.Matrix([[sp.Rational(round(18 * x), 18) for x in delta] + [0] * 6])
        odd = [int(2 * x) % 2 for x in amb * m.form * m.coords.T]
        k = odd.index(1)
        rows = [m.coords.row(i) + (m.coords.row(k) if o and i != k else sp.zeros(1, 30))
                for i, o in enumerate(odd)]
        rows[k] = 2 * m.coords.row(k)
        big = sp.Matrix.vstack(*rows, amb)
        den = int(sp.ilcm(*[x.q for x in big]))
        h, _, r = _int_row_reduce(np.array((big * den).tolist(), dtype=object))
        assert r == 28
        self.coords = sp.Matrix([[sp.Rational(int(x), den) for x in row] for row in h[:r]])
        self.m, self.form, self.ku, self.kw = m, m.form, m.ku, m.kw
        self.gram = self.coords * self.form * self.coords.T
        assert abs(self.gram.det()) == 1 and all(x.q == 1 for x in self.gram)
        assert all(self.gram[i, i] % 2 == 0 for i in range(28))
        g3 = self.coords * m.action(3) * self.form * self.coords.T
        self.no_doubling = all(g3[i, i] % 2 == 0 for i in range(28))

    def matched(self, h):
        """3 p^2 integer for every charge p of the theta sector (coset I* + h)."""
        x = np.array(self.coords.tolist(), float)[:, :24]
        x = (x + x @ np.array(self.m.action(1).tolist(), float)[:24, :24]) / 2
        g = np.array(self.form.tolist(), float)[:24, :24]
        a = np.r_[3 * h @ g @ h, 3 * np.einsum("ni,ij,nj->n", x, g, x) + 6 * x @ g @ h,
                  (6 * x @ g @ x.T).ravel()]
        return np.abs(a - np.round(a)).max() < 1e-6

    def action_in_basis(self, k):
        out = self.coords * self.m.action(k) * self.form * self.coords.T * self.gram.inv()
        assert all(x.q == 1 for x in out)
        return out


def quotients(m, b, g, fs, form, rng, kind):
    """(quotient, delta, h): colour kept, one more SU(3) of the exchanged blocks cut to SU(2) x U(1)
    with F.root = 1 on the SU(2), F.delta and F.h integer for the same F."""
    met = np.array(C.tolist(), float)
    fsw = fs[:, :6] @ met @ ROOTS.T
    for x in shifts(b, g, rng, lambda x: True):
        al = ROOTS @ met @ x[:6] * 2
        keep = np.abs(al - np.round(al)) < 1e-9
        y = fs @ form @ x
        ok = np.abs(y - np.round(y)) < 1e-9
        d = rng.integers(0, 2, (4000, len(b)))
        d = d[np.round(np.einsum("ni,ij,nj->n", d, g, d)) % 8 == 0]
        for z in d @ b / 2:
            t = ROOTS @ met @ z[:6] * 2                      # phase of the current (sum of both)
            left = keep & (np.abs(t / 2 - np.round(t / 2)) < 1e-9)
            f2 = fs @ form @ z
            good = ok & (np.abs(f2 - np.round(f2)) < 1e-9)
            if left.sum() not in (8, 10, 14) or not good.any() or not z.any():
                continue
            r = ROOTS[left]
            ip = r @ met @ r.T
            size = (np.abs(ip) > .5).sum(1)                  # 6 inside an A2, 2 inside an A1
            weak = np.flatnonzero(left)[size == 2]
            col = np.flatnonzero(left)[size == 6]
            if not len(weak) or not len(col):
                continue
            if not ((np.abs(fsw[good][:, weak]) == 1).any(1)
                    & (np.abs(fsw[good][:, col]) > .5).any(1)).any():
                continue
            try:
                q = Quotient(m, z)
            except AssertionError:
                continue
            if q.no_doubling and q.matched(x):
                yield q, z, x
                break


def run(m, x, kind, fs, form):
    h = [sp.Rational(round(18 * y), 18) for y in x]
    o = orbifold(m, h, kind)
    spec = fa.spectrum(o)
    rd = Reading(o, spec)
    good, rs = readings(rd, fs, x, form)
    zero = (Fr(0),) * o.I.r
    return {"twist": kind, "18 h": [round(18 * y) for y in x], "group": summary(rd),
            "det I": int(o.I.G.det()) if hasattr(o.I.G, "det") else None,
            "N": str(fa.supersymmetries(o, spec)),
            "vectors in twisted sectors": rd.twisted_vectors, "Weyl": sum(rd.all.values()),
            "nonabelian cubic anomaly": bool(cubic(rd) > 1e-6),
            "U(1) anomaly": bool(not anomaly_free(spec)),
            "neutral untwisted chiral multiplets": rd.left[zero][0] - o.I.r,
            "adjoints by sector": adjoints(rd), "F": good, "readings": [
                {"weak": k[0], "times": v[0], "net": {str(a): c for a, c in k[1]},
                 "pairs": v[1], "SM": dict(k[1]) == {a: 3 for a in FAMILY}}
                for k, v in rs.items()]}


def search(args):
    """Quotients by an order-2 gauge shift: python FILE quotient CASE N SEED KIND LOG."""
    case, count, seed, kind, log = args[0], int(args[1]), int(args[2]), args[3], Path(args[4])
    m = model(case, kind)
    b, g = lattice_i(m, kind)
    form = np.array(m.form[:24, :24].tolist(), float)
    fs = f_vectors(m)
    gen = quotients(m, b, g, fs, form, np.random.default_rng(seed), kind)
    for q, z, x in itertools.islice(gen, count):
        t = time.time()
        try:
            row = run(q, x, kind, fs, form)
        except AssertionError as e:
            row = {"inconsistent": str(e)[:80]}
        row = {"case": case, "18 delta": [round(18 * y) for y in z], **row}
        with log.open("a") as f:
            f.write(json.dumps(row) + "\n")
        print(row.get("group"), row.get("Weyl"), [(r["weak"], r["SM"], r["net"]) for r in
                                                  row.get("readings", [])],
              round(time.time() - t), "s", flush=True)


def main(args):
    if args[0] == "quotient":
        return search(args[1:])
    case, count, seed, kind = args[0], int(args[1]), int(args[2]), args[3]
    m = model(case, kind)
    b, g = lattice_i(m, kind)
    form = np.array(m.form[:24, :24].tolist(), float)
    fs = f_vectors(m) if case == "A" else np.array(f_vectors(m))
    print("rank I", len(b), "det", round(np.linalg.det(g)), "F vectors", len(fs), flush=True)

    def pick(x):
        y = fs @ form @ x
        return (np.abs(y - np.round(y)) < 1e-9).any()
    out, gen = [], shifts(b, g, np.random.default_rng(seed), pick)
    for _ in range(count):
        t, x = time.time(), next(gen)
        h = [sp.Rational(round(18 * y), 18) for y in x]
        o = orbifold(m, h, kind)
        try:
            spec = fa.spectrum(o)
        except AssertionError as e:
            print("inconsistent", str(e)[:80], flush=True)
            continue
        rd = Reading(o, spec)
        good, rs = readings(rd, fs, x, form)
        row = {"case": case, "twist": kind, "18 h": [round(18 * y) for y in x],
               "group": summary(rd), "N": str(fa.supersymmetries(o, spec)),
               "vectors in twisted sectors": rd.twisted_vectors, "Weyl": sum(rd.all.values()),
               "nonabelian cubic anomaly": bool(cubic(rd) > 1e-6), "U(1) anomaly": bool(
                   not anomaly_free(spec)),
               "neutral untwisted chiral multiplets":
               rd.left[(Fr(0),) * len(b)][0] - len(b), "adjoints by sector": adjoints(rd),
               "F": good, "readings": [
                   {"weak": k[0], "times": v[0], "net": {str(a): c for a, c in k[1]},
                    "pairs": v[1], "SM": dict(k[1]) == {a: 3 for a in FAMILY}}
                   for k, v in rs.items()]}
        out.append(row)
        print(json.dumps(row), round(time.time() - t), "s", flush=True)
    if "--save" in args:
        old = json.loads(OUT.read_text()) if OUT.exists() else []
        OUT.write_text(json.dumps(old + out, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
