r"""A Z6-I class of rank 12 with D_1 = 3 (task quotient-three): all its order-6 shifts.

quotient_three_flux.py finds it as an order-3 quotient of the 6A frame E4B by a shift that moves the
fixed points. Gamma has left roots E6^3; theta exchanges two E6 and turns a rootless left R^4 by
(1/6, 1/3). I = E6 (level 1) + E6 (level 2) with glue, det 64; D_1, D_2, D_3 = 3, 9, 2.

Shifts: theta^6 = 1 needs 6 h in I; level matching 3 h^2 = 2/3 mod 1. Modulo I* and the Weyl group
of E6 x E6 they are pairs of Kac labels (order 6 and order 3), modulo the glue rotations and -1.
Each class: (i) the exact modular engine; (ii) a count of lattice vectors, by charge:
    U    roots x with theta^2 x = x, 2 x.h = 1/3:  3 per pair; fixed x: 2 (x.h = 1/6) or 1 (2/3)
    T1   x in I* + h, x^2 = 8/9, 5/9, 2/9:         3, 3, 6 (three points, left oscillators)
    T2   x in I_2* + 2h, x^2 = 14/9, 8/9, 2/9:     nine points, trace of theta 3 or -3:
         9, 18, 45 per pair; fixed x: 6 or 3, 9, 24 or 21
    T3   fixed x in I_3* + 3h, x^2 = 1:            +1, -1 or 0; triples give 0
The signs are fixed by the engine on the first classes; the others are predictions.
Readings: colour A2 and weak A1 of level 2 (norm 1), F in I, F^2 = 4, F.(a, b, w) = (1, 0, 1).
Needs the files named in quotient_three_flux.py and quotient_three.py.

`types`: all the lattices of rank 12 (frame E4B) and 10 (frame E4A) with room for colour, weak and
F. E4B: the one above and five order-3 gauge quotients of it, det 576, D_1, D_2 = 1, 3 (T1 and T2
divided by 3). E4A: a third E6 is turned too, I = D4 (level 1) + E6 (level 2) with glue. For each:
every h in I / 6 modulo I* and the Weyl group at h = 0, with the count, and some with the engine.
Memory: up to 1.1 GB (engine on det 6912; labels of the 5 million shifts of det 64).
Run: python FILE [LOG], or python FILE types [frame]
"""

import itertools
import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import e6_next_class as nc
import e6_z6i_index as zi
import numpy as np
import sympy as sy
import verify_sixa_frames as vf
from quotient_three_flux import ONE, kernel, maximal, norm, quotient, reduce
from verify_610_hamiltonian import short

from strings4d import front_a3 as fa
from strings4d.front_b25 import green_schwarz
from strings4d.leech import _int_row_reduce

OUT = Path(__file__).parents[1] / "data/quotient_three_rank12.json"
FAM = [(0, 1, 1, 1), (1, 0, 0, -4), (1, 0, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6)]   # Q, u, d, L, e
EPS = 1e-6


HALF, THIRD = Fr(1, 2), Fr(1, 3)
# det(1 - theta) on N, left angles, and for T1 and T2 the (9 x^2, states, their trace of theta) per
# fixed point: left oscillators included, theta^2 = 1 on every massless state
FRAMES = {"E4B": (576, [HALF] * 3 + [THIRD, Fr(1, 6)], ((8, 1), (5, 1), (2, 2)),
                  ((14, 1, 1), (8, 2, 0), (2, 5, 1))),
          "E4A": (6912, [HALF] * 4 + [THIRD] * 2, ((5, 1),), ((14, 1, 1), (8, 2, 2), (2, 5, 5)))}


class Lattice:
    def __init__(self, frame="E4B", shift="0000000000000000001020001000"):
        """Gamma' for the order-3 shift c.b/3 of the 6A frame, c given by its 28 digits."""
        full, self.angles, self.t1, self.t2 = FRAMES[frame]
        m = vf.six_a_model(frame)
        act, g = np.array(m.action_in_basis(1).tolist(), int), np.array(m.gram.tolist(), int)
        b = quotient(np.array([int(x) for x in shift]), g)
        right = np.round(18 * np.array(m.coords.tolist(), float)[:, 24:]).astype(int)
        left = reduce(kernel(b @ right) @ b, g)
        x = short((left @ g @ left.T) / 9., np.zeros(22), 2.0) @ left / 3
        x = x[np.abs(norm(x, g) - 2) < EPS]
        mean = sum(np.linalg.matrix_power(act, i) for i in range(6)) / 6
        th = maximal(act, x[np.abs(x @ mean).max(1) < EPS], g)
        a = b @ th @ np.linalg.inv(b)
        self.a, self.g = np.round(a).astype(int), np.round((b @ g @ b.T) / 9.).astype(int)
        assert np.abs(a - self.a).max() < EPS and (self.a @ self.g @ self.a.T == self.g).all()
        assert (np.linalg.matrix_power(self.a, 6) == ONE).all()
        for k in (1, 3):                                       # standard lift: no order doubling
            f = kernel(np.linalg.matrix_power(self.a, 2 * k % 6) - ONE) if k == 1 else ONE
            assert not (np.diag(f @ np.linalg.matrix_power(self.a, k) @ self.g @ f.T) % 2).any()
        co = sy.Matrix(b.tolist()) / 3 * m.coords
        self.gl = co * sy.diag(m.form[:24, :24], sy.zeros(6)) * co.T
        self.gr = co * sy.diag(sy.zeros(24), -m.form[24:, 24:]) * co.T
        self.x = np.round(x @ np.linalg.inv(b / 3.)).astype(int)
        self.i = reduce(kernel(self.a - ONE), self.g)
        self.gi = self.i @ self.g @ self.i.T
        self.gin = np.linalg.inv(self.gi.astype(float))
        self.det = round(np.linalg.det(self.gi))
        f = np.round(short(self.gi.astype(float), np.zeros(len(self.i)), 4.0)).astype(int)
        self.f4 = f[norm(f, self.gi) == 4]
        self.cosets = {d: self.dual(d) for d in (1, 2, 3)}
        # fixed points D_1, D_2 and |trace of theta on those of theta^2| (Heisenberg group H_2)
        self.d1 = round(np.sqrt(full / self.det))
        f2 = kernel(self.a @ self.a - ONE)
        self.d2 = round(np.sqrt(243 / np.linalg.det((f2 @ self.g @ f2.T).astype(float))))
        self.tr = self.d1                                      # H_2^theta = 3-part of H_1

    def dual(self, d):
        """LLL basis of the vectors of I_d* without right-moving part."""
        f = kernel(np.linalg.matrix_power(self.a, d) - ONE)
        b = np.linalg.inv((f @ self.g @ f.T).astype(float)) @ f
        rp = b @ np.array(self.gr.tolist(), float)
        if np.abs(rp).max() > EPS:
            k = np.lcm.reduce([Fr(float(x)).limit_denominator(2000).denominator
                               for x in rp.ravel()])
            _, u, r = _int_row_reduce(np.round(rp * k).astype(int).astype(object).tolist())
            b = np.array([[int(x) for x in y] for y in u[r:]]) @ b
        b = np.round(np.array(fa._lll(b @ self.g @ b.T).tolist(), float)) @ b
        gg = b @ self.g @ b.T
        return b, gg, np.linalg.inv(gg)

    def weyl(self):
        w, f = np.round(short(self.gi.astype(float), np.zeros(12), 2.0)).astype(int), self.f4
        r1 = w[norm(w, self.gi) == 2]
        f2 = f[((f @ self.gi) % 2 == 0).all(1)]                 # F / 2 in I*: roots of level 2
        f2 = f2[(f2 @ self.gi @ r1.T == 0).all(1)]
        assert len(r1) == len(f2) == 72
        self.e6 = []
        for r in (r1, f2):
            v = np.random.default_rng(1).normal(size=12)
            p = r[r @ self.gi @ v > 0]
            pos = {tuple(x) for x in p}
            s = np.array([x for x in p if not any(tuple(x - y) in pos for y in p)])
            ip = s @ self.gi @ s.T
            marks = np.round(p @ self.gi @ s.T @ np.linalg.inv(ip.astype(float))).astype(int)
            top = marks[np.argmax(marks.sum(1))]
            # rows w_i with s_i.w_j = delta (level 1), (s_i / 2).w_j = delta (level 2)
            fund = np.linalg.inv(ip.astype(float)) @ s * ip[0, 0] / 2
            ext = np.zeros((7, 7), int)
            ext[1:, 1:] = ip * 2 // ip[0, 0]
            ext[0, 1:] = ext[1:, 0] = -(top @ ext[1:, 1:])
            ext[0, 0] = 2
            sym = [q for q in itertools.permutations(range(7)) if (ext[np.ix_(q, q)] == ext).all()]
            assert len(sym) == 6 and top.sum() == 11
            self.e6.append((top, fund, sym))

    def shifts(self):
        """{class: 6 h}, h in coordinates of I."""
        (m1, w1, s1), (m2, w2, s2) = self.e6
        one = tuple(range(7))

        def cyc(sym):
            return [q for q in sym if q == one or q[q[q[0]]] == 0 and q[0]]

        def vec(q, w):
            return w[q[0] - 1] if q[0] else np.zeros(12)
        f1, f2 = (next(q for q in s if q[0] == 0 and q != one) for s in (s1, s2))
        ok = [(p, q) for p in cyc(s1) for q in cyc(s2)
              if np.abs((y := self.gi @ (vec(p, w1) + vec(q, w2) / 2)) - np.round(y)).max() < EPS]
        assert len(ok) == 3
        ok += [(tuple(p[i] for i in f1), tuple(q[i] for i in f2)) for p, q in ok]
        out, n = {}, 0
        for t in itertools.product(range(7), repeat=6):
            if m1 @ t > 6:
                continue
            for u in itertools.product(range(4), repeat=6):
                if m2 @ u > 3:
                    continue
                h = (t @ w1 + u @ w2) / 6
                if np.abs(6 * h - np.round(6 * h)).max() > EPS:
                    continue
                if abs((3 * h @ self.gi @ h + 1 / 3 + EPS) % 1) > 1e-5:
                    continue
                n += 1
                tt, uu = (6 - int(m1 @ t), *t), (3 - int(m2 @ u), *u)
                key = min((tuple(tt[i] for i in p), tuple(uu[i] for i in q)) for p, q in ok)
                out.setdefault(key, np.round(6 * h).astype(int).tolist())
        print("shifts", n, "classes", len(out), flush=True)
        return dict(sorted(out.items()))

    def orbifold(self, h6):
        h = [sum(Fr(int(h6[i]), 6) * int(self.i[i, j]) for i in range(len(self.i)))
             for j in range(28)]
        ang, v = nc.TWISTS["Z6-I"]
        return fa.Orbifold(6, self.gl, self.gr, sy.Matrix(self.a.tolist()), h, self.angles, ang, v)

    def engine(self, orb, spec):
        """{sector: left-handed fermions by charge 72 x.b_i}; theta^k and theta^-k added."""
        m = np.round(self.i @ np.linalg.pinv(np.array(orb.I.basis.tolist(), float))).astype(int)
        out = {k: Counter() for k in range(4)}
        for k, st in spec.items():
            for (c, r, _), n in st.items():
                if r[0] == -nc.HALF:
                    q = np.round(72 * m @ np.array([float(y) for y in c])).astype(int)
                    out[min(k, 6 - k)][tuple(q.tolist())] += n
        return out

    def points(self, d, s, bound):
        b, gg, gi = self.cosets[d]
        c = s @ self.g @ b.T @ gi
        assert np.abs(c @ b - s).max() < EPS
        x = short(gg, c - np.floor(c + 1e-7), bound) @ b
        return x, norm(x, self.g), norm(x @ self.a - x, self.g) < 1e-4

    def count(self, h6):
        """{sector: net left-handed number by charge}."""
        h, out = np.array(h6) / 6 @ self.i, {}

        def put(k, x, n):
            c = out.setdefault(k, Counter())
            for q, y in zip(np.round(72 * x @ self.g @ self.i.T).astype(int), n, strict=True):
                c[tuple(q.tolist())] += y
        x, hh = self.x, self.x @ self.g @ h
        fx = (x @ self.a == x).all(1)
        ok = (x @ self.a @ self.a == x).all(1) & (np.abs((2 * hh) % 1 - 1 / 3) < 1e-5)
        put(0, x[ok], (1.5 + np.where(fx, np.where(np.abs(hh % 1 - 1 / 6) < 1e-5, .5, -.5), 0))[ok])
        x, n, _ = self.points(1, h, self.t1[0][0] / 9)
        for v, k in self.t1:
            s = np.abs(n - v / 9) < EPS
            put(1, x[s], np.full(s.sum(), k * self.d1))
        x, n, fx = self.points(2, 2 * h, 14 / 9)
        sg = np.round(np.sin(6 * np.pi * (x @ self.g @ h) - np.pi / 6), 6)  # 3 x.h = 1/3: +1
        for v, k, t in self.t2:
            s = np.abs(n - v / 9) < EPS
            assert np.isin(np.abs(sg[s & fx]), 1).all() or not t
            put(2, x[s], (k * self.d2 - t * self.tr * np.where(fx, sg, 0))[s] / 2)
        x, n, fx = self.points(3, 3 * h, 1.)
        x = x[fx & (np.abs(n - 1) < EPS)]
        f = 1.5 * norm(x - 3 * h, self.g) + x @ self.g @ h - 1.5 * norm(h[None], self.g)[0]
        f = np.round(6 * f).astype(int) % 6
        put(3, x, np.where(f == 3, .5, np.where(f == 5, -.5, 0)))
        return out



def net(c):
    out = Counter()
    for q, n in c.items():
        out[q] += n
        out[tuple(-y for y in q)] -= n
    return out


def echelon(g, p):
    """(rows y, rows w = y g mod p in echelon form, pivots): the image of y -> y g mod p."""
    w, y, piv = g % p, np.eye(len(g), dtype=int), []
    for c in range(len(g)):
        k = next((i for i in range(len(piv), len(g)) if w[i, c]), None)
        if k is None:
            continue
        n = len(piv)
        w[[n, k]], y[[n, k]] = w[[k, n]], y[[k, n]]
        z = pow(int(w[n, c]), -1, p)
        w[n], y[n] = w[n] * z % p, y[n] * z % p
        for i in range(len(g)):
            if i != n:
                y[i] = (y[i] - w[i, c] * y[n]) % p
                w[i] = (w[i] - w[i, c] * w[n]) % p
        piv.append(c)
    return y[:len(piv)], w[:len(piv)], piv


def roots_at(lat, h6):
    """Charges (coordinates of I) of the massless vectors for the shift h, and their norms."""
    x, hh, out = lat.x, lat.x @ lat.g @ (np.array(h6) @ lat.i) / 6, []
    y, left = x, np.ones(len(x), bool)
    for d in (1, 2, 3, 6):
        y = x @ np.linalg.matrix_power(lat.a, d)
        s = left & (y == x).all(1)
        left &= ~s
        ok = s & (np.abs(d * hh - np.round(d * hh)) < 1e-5)
        out.append(x[ok] @ lat.g @ lat.i.T @ lat.gin)
    q = np.unique(np.round(np.vstack(out), 6), axis=0)
    return q, np.round(norm(q, lat.gi), 4)


def simple_roots(rt, n, gi):
    v = np.random.default_rng(1).normal(size=len(gi)) @ gi
    pos = rt[rt @ v > 0]
    if not len(pos):
        return pos
    co = 2 * pos / norm(pos, gi)[:, None]
    # a positive root is simple iff its reflection makes one positive root negative
    ref = pos[None] - (pos @ gi @ co.T).T[:, :, None] * pos[:, None]
    neg = (ref @ v < -EPS).sum(1)
    return pos[neg == 1]


def orbits(lat):
    """One 6 h per orbit of the level-matched shifts modulo I*, the Weyl group at h = 0 and -1."""
    g = lat.gi.astype(int)
    parts = [(p, *echelon(g, p)) for p in (3, 2)]
    codes = [np.array(list(itertools.product(range(p), repeat=len(y)))) for p, y, _, _ in parts]
    size = [len(c) for c in codes]
    # y = 4 y3 + 3 y2 mod 6 has the residues y3 mod 3 and y2 mod 2
    y3, y2 = codes[0] @ parts[0][1], codes[1] @ parts[1][1]
    n3 = norm(4 * y3, g)
    n2 = norm(3 * y2, g)
    cross = 24 * (y3 @ g @ y2.T)
    good = ((n3[:, None] + n2[None] + cross) % 12 == 8).ravel()
    rt, n = roots_at(lat, np.zeros(len(g), int))
    gens = [np.eye(len(g)) - 2 * np.outer(g @ a, a) / (a @ g @ a) for a in simple_roots(rt, n, g)]
    gens.append(-np.eye(len(g)))
    lab = np.where(good, np.arange(size[0] * size[1]), -1).astype(np.int32)
    perms = []
    for m in gens:
        assert np.abs(m - np.round(m)).max() < EPS
        m, two = np.round(m).astype(int), []
        for (p, _, _, piv), y in zip(parts, (y3, y2), strict=True):
            w = (y @ m @ g % p)[:, piv]
            two.append(w @ p**np.arange(len(piv))[::-1])
        perms.append((two[0][:, None] * size[1] + two[1][None]).ravel().astype(np.int32))
    while True:
        old = lab.copy()
        for q in perms:
            assert (good[q] == good).all()
            lab = np.minimum(lab, lab[q])
        if (lab == old).all():
            break
    reps = np.flatnonzero(good & (lab == np.arange(len(lab))))
    hs = [((4 * y3[r // size[1]] + 3 * y2[r % size[1]]) % 6).tolist() for r in reps]
    return hs, int(good.sum()), len(gens) - 1


def readings(lat, h6, left):
    """{(net Q, u, d, L, e | other net multiplets | roots with SM charges only): frames}, frames
    with F dominant for the unbroken group (every other one is a Weyl image)."""
    gi = lat.gi
    rt, n = roots_at(lat, h6)
    one = rt[n == 1]
    f = lat.f4[np.abs((y := lat.f4 @ gi @ np.array(h6) / 6) - np.round(y)) < EPS]
    sim = simple_roots(rt, n, gi)
    if len(sim):
        f = f[(f @ gi @ sim.T > -EPS).all(1)]
    out, cache = Counter(), {}
    if not len(one) or not len(f):
        return Counter(n.tolist()), out
    oo, ip = np.round(one @ gi @ one.T, 4), np.round(f @ gi @ one.T, 4)
    tot = Counter()
    for c in left.values():
        tot.update(c)
    tot = {q: k for q, k in net(tot).items() if abs(k) > EPS}
    q, k = np.array(list(tot)) / 72 @ lat.gin, np.array(list(tot.values())) / 2
    lab1, qf = np.round(2 * q @ gi @ one.T).astype(int), 6 * q @ gi @ f.T
    for s in range(len(f)):
        for i in np.flatnonzero(ip[s] == 1):
            for j in np.flatnonzero((ip[s] == 0) & (oo[i] == -.5)):
                for w in np.flatnonzero((ip[s] == 1) & (oo[i] == 0) & (oo[j] == 0)):
                    lab = lab1[:, [i, j, w]]
                    y = np.round(qf[:, s] - 4 * lab[:, 0] - 2 * lab[:, 1] - 3 * lab[:, 2], 3)
                    ck = (lab.tobytes(), y.tobytes())
                    if ck not in cache:
                        d = zi.content(lab, y, k)
                        v = [d.get(a, 0) - d.get((a[1], a[0], a[2], -a[3]), 0) for a in FAM]
                        ex = [a for a in d if a not in FAM
                              and (a[1], a[0], a[2], -a[3]) not in FAM]
                        sg = -1 if v[0] < 0 or v[0] == 0 and v[4] < 0 else 1
                        span = np.stack([one[i], one[j], one[w], f[s]]) @ gi
                        pr = np.linalg.pinv(span @ lat.gin @ span.T)
                        inside = norm(rt @ span.T, pr) - norm(rt, gi)
                        cache[ck] = (*(int(round(sg * a)) for a in v), len(ex),
                                     int((np.abs(inside) < 1e-5).sum()))
                    out[cache[ck]] += 1
    return Counter(n.tolist()), out


def exact(lat, h6):
    """(engine minus count by sector, row of properties) from the exact engine."""
    orb = lat.orbifold(h6)
    spec = fa.spectrum(orb)
    left, cnt, diff = lat.engine(orb, spec), lat.count(h6), []
    for k in range(4):
        a, b = net(left[k]), net(cnt.get(k, {}))
        diff.append(float(sum(abs(a[q] - b[q]) for q in {*a, *b} if any(q))))
    gb = fa.gauge_bosons(spec)
    rt, _ = roots_at(lat, h6)
    assert sum(any(c) for c, _ in gb[0]) == len(rt)
    return {"twisted vectors": sum(sum(v.values()) for k, v in gb.items() if k),
            "N": str(fa.supersymmetries(orb, spec)),
            "Weyl fermions": sum(fa.weyl_fermions(spec).values()), "tachyons": fa.tachyons(orb),
            "Green-Schwarz": [str(x) for x in green_schwarz(orb, spec)],
            "engine minus count, by sector": diff}


# (frame, det I, roots, roots fixed by theta): digits of c, shift c.b/3
TYPES = {
    ("E4B", 64, 216, 72): "0000000000000000002010101000",
    ("E4B", 576, 216, 72): "0000000000002010211020100000",
    ("E4B", 576, 162, 18): "0000000000001020001020001000",
    ("E4B", 576, 108, 72): "0000210000210000002010101000",
    ("E4B", 576, 90, 30): "0200210200210100211020001000",
    ("E4B", 576, 54, 18): "0000120000120000122010101000",
    ("E4A", 768, 216, 24): "0000000000000011000000101000",
    ("E4A", 6912, 162, 6): "0000000000001001010200100000",
    ("E4A", 6912, 108, 24): "0000120000121001000000001000",
    ("E4A", 6912, 90, 6): "0200120200120022020000001000",
    ("E4A", 6912, 54, 6): "0000210000210022010200001000",
}


def types():
    """All the shifts of the lattices of rank 12 and 10 (count of vectors), three of each with the
    engine. A class is (Q, u, d, L, e) complete if the five numbers agree, nothing else is net."""
    path, t0 = OUT.with_name("quotient_three_low_rank.json"), time.time()
    out = json.loads(path.read_text()) if path.exists() else {}
    for kind, c in TYPES.items():
        if sys.argv[2:] and kind[0] not in sys.argv[2:]:
            continue
        lat, name = Lattice(kind[0], c), "{}: det {}, {} roots, {} fixed".format(*kind)
        fixed = int((lat.x @ lat.a == lat.x).all(1).sum())
        assert (lat.det, len(lat.x), fixed) == kind[1:]
        hs, total, gens = orbits(lat)
        stat, best, spread = Counter(), {}, set()
        print(name, "level-matched shifts", total, "orbits", len(hs), "simple roots", gens,
              round(time.time() - t0), "s", flush=True)
        for h6 in hs:
            _, read = readings(lat, h6, lat.count(h6))
            stat["with a reading"] += bool(read)
            for free in (True, False):
                full = {r[0] for r in read if (r[6] == 8) == free and not r[5]
                        and len(set(r[:5])) == 1}
                for n in full:
                    stat["outside SU(5)" if free else "inside SU(5)", n] += 1
                    best.setdefault((free, n), h6)
            spread |= {r[0] for r in read if r[6] == 8}
        rng = np.random.default_rng(6)
        few = 3 if lat.det < 6912 else 1                      # the engine is slow for det 6912
        test = [hs[i] for i in rng.permutation(len(hs))[:few]]
        test += [best[k] for k in ((True, 3), (False, 3)) if k in best]
        rows = [{"6 h": h6, **exact(lat, h6)} for h6 in test]
        out[name] = {"c": c, "rank": len(lat.i), "D_1, D_2": [lat.d1, lat.d2],
                     "level-matched shifts": total, "orbits": len(hs),
                     "with a reading": stat["with a reading"],
                     **{w: sorted([k[1], v] for k, v in stat.items() if k[0] == w)
                        for w in ("outside SU(5)", "inside SU(5)")},
                     "net Q outside SU(5)": sorted(spread),
                     "examples of 6 h [outside SU(5), families, 6 h]":
                     [[*k, h] for k, h in sorted(best.items())], "engine": rows}
        print(json.dumps(out[name])[:1500], round(time.time() - t0), "s", flush=True)
        path.write_text(
            "{\n" + ",\n".join(f"{json.dumps(k)}: {json.dumps(v)}" for k, v in out.items())
            + "\n}\n", encoding="utf8", newline="\n")


def main():
    lat = Lattice()
    lat.weyl()
    assert (lat.det, len(lat.x), lat.d1, lat.d2) == (64, 216, 3, 9)
    log = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    done = [json.loads(x) for x in log.read_text().splitlines()] if log and log.exists() else []
    for key, h6 in lat.shifts().items():
        if any(r["Kac labels"] == [list(x) for x in key] for r in done):
            continue
        t0 = time.time()
        roots, read = readings(lat, h6, lat.count(h6))
        row = {"Kac labels": [list(x) for x in key], "6 h": h6,
               "roots of level 1, 2": [roots.get(2, 0), roots.get(1, 0)], **exact(lat, h6),
               "readings [Q, u, d, L, e, other, roots]": sorted([*k, n] for k, n in read.items())}
        done.append(row)
        if log:
            with log.open("a", encoding="utf8", newline="\n") as fh:
                fh.write(json.dumps(row) + "\n")
        print(json.dumps(row)[:400], round(time.time() - t0), "s", flush=True)
    OUT.write_text("[\n" + ",\n".join(json.dumps(r) for r in done) + "\n]\n", encoding="utf8",
                   newline="\n")


if __name__ == "__main__":
    types() if sys.argv[1:2] == ["types"] else main()
