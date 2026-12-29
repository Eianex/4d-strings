# ruff: noqa: E501, E741
"""CORE-16: third count of the strings built on g = exp(2 pi i Y) in two E8.

Nothing is imported from core_families or core_bridge. The input is only the group elements.

Idea. A right-only turn of the E6 lattice without fixed vectors is conjugate, inside the group E6, to a
shift u of the same lattice. Then the whole string is a lattice with shifts:
    G = (V, V, 0 | u ; v),   H = (h1, h2, h3 | 0 ; 0),
    momenta (E8, E8, E6* | E6* ; SO(8) spinor or vector), the two E6* in the same class,
with no fixed points, no oscillators for charged states and no index. Sector (k, l), P = p + kG + lH:
    phase of g:  G.P - k G^2/2 + l n/3          (integer for a state that survives)
    phase of h:  H.P - l H^2/2 - k (G.H) - k n/3
    masses:      P_L^2 = 2,   P_R^2 + r^2 = 1.
n = 0, 1, 2 is the free phase between g and h. The products are (left) - (right).
Double precision; every phase and norm is a multiple of 1/72 and is tested to 1e-6.

Usage: core_check.py [OUTPUT.json]
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np

EPS = 1e-9


# ---------- lattices ----------
def e8_vectors(top=4):
    out = {}
    rng = [-2, -1, 0, 1, 2]
    for x in itertools.product(rng, repeat=8):
        n = sum(a * a for a in x)
        if n <= top and sum(x) % 2 == 0:
            out[x] = n
    half = [-1.5, -0.5, 0.5, 1.5]
    for x in itertools.product(half, repeat=8):
        n = sum(a * a for a in x)
        if n <= top + EPS and sum(x) % 2 == 0:
            out[x] = n
    return np.array(sorted(out))


def e8_simple():
    e = np.eye(8)
    a1 = 0.5 * (e[0] + e[7] - e[1:7].sum(0))
    return np.array([a1, e[0] + e[1]] + [e[i + 1] - e[i] for i in range(6)])


def simple_of(roots):
    """Simple roots of a root system given as rows, with a fixed generic direction."""
    if not len(roots):
        return np.zeros((0, roots.shape[1]))
    w = np.array([1.0, 0.7312, 0.5513, 0.4171, 0.3037, 0.2219, 0.1613, 0.1171] * 4)[: roots.shape[1]]
    w = w * np.exp(-0.31 * np.arange(len(w))) + np.sqrt(np.arange(len(w)) + 2.0) * 0.0137
    pos = roots[roots @ w > 0]
    keys = {tuple(np.round(p, 6)) for p in pos}
    return np.array([p for p in pos if not any(tuple(np.round(p - q, 6) + 0.0) in keys for q in pos)])


def components(roots):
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
        base = s[sorted(comp)]
        proj = np.linalg.pinv(base) @ base
        n = int(sum(np.linalg.norm(r - r @ proj) < 1e-6 for r in roots))
        out.append((len(comp), n))
    names = {}
    for r in range(1, 12):
        names[(r, r * (r + 1))] = f"SU({r + 1})"
        if r >= 4:
            names[(r, 2 * r * (r - 1))] = f"SO({2 * r})"
    names.update({(6, 72): "E6", (7, 126): "E7", (8, 240): "E8"})
    return sorted(names.get(c, str(c)) for c in out)


E8V = e8_vectors(4)
E8N = (E8V**2).sum(1)
S8 = e8_simple()
HIGH = np.array([2, 3, 4, 6, 5, 4, 3, 2]) @ S8  # highest root, Bourbaki marks

# E6 = vectors of E8 orthogonal to an A2 made of the last two simple roots (Bourbaki 7, 8).
A2 = S8[6:8]


def e6_data():
    r = E8V[abs(E8N - 2) < EPS]
    roots = r[(abs(r @ A2.T) < EPS).all(1)]
    s = simple_of(roots)
    assert len(roots) == 72 and len(s) == 6
    proj = np.eye(8) - np.linalg.pinv(A2) @ A2
    # E6* = projection of E8; class = the A2 label
    x = E8V @ proj
    cls = np.round(E8V @ (A2[0] - A2[1])).astype(int) % 3
    seen = {}
    for v, c in zip(np.round(x, 8), cls, strict=False):
        seen[tuple(v + 0.0)] = c
    vec = np.array(sorted(seen))
    return roots, s, vec, np.array([seen[tuple(v)] for v in vec])


R6, S6, E6V, E6C = e6_data()
E8E6 = E6V[E6C == 0]
DUAL6 = np.linalg.pinv(S6).T  # coweights of E6, rows
DUAL8 = np.linalg.inv(S8).T


def marks6():
    top = R6[np.argmax(R6 @ DUAL6.sum(0))]
    return top, np.round(top @ DUAL6.T).astype(int)


def e6_shifts(order):
    _, m = marks6()
    for s in itertools.product(*[range(order // a + 1) for a in m]):
        if (np.array(s) * m).sum() <= order:
            yield np.array(s) @ DUAL6 / order


def turn_shift(turn, order):
    """Shift u of E6 conjugate to the lattice turn: same trace on the 78 for every power.
    Traces of the turn: rotation of the Cartan part plus the roots it leaves fixed (with sign +)."""
    want = []
    for j in range(1, order):
        t = sum(2 * np.cos(2 * np.pi * j * a / order) for a in turn)
        want.append(t)
    best = []
    # u^2/2 is the energy of the twisted ground state: sum of a(1-a)/2 per plane
    energy = sum(Fr(a, order) * (1 - Fr(a, order)) / 2 for a in turn)
    for u in e6_shifts(order):
        if abs(np.gcd.reduce(np.round(order * (R6 @ u)).astype(int).tolist() + [order]) - 1) > 0:
            continue
        ph = R6 @ u
        tr = [6 + np.cos(2 * np.pi * j * ph).sum() for j in range(1, order)]
        full = [j for j in range(1, order) if all((j * a) % order for a in turn)]
        if all(abs(tr[j - 1] - want[j - 1]) < 1e-6 for j in full):
            near = E8E6[int(np.argmin(((E8E6 + u) ** 2).sum(1)))]
            while ((u + near) ** 2).sum() < u @ u - 1e-9:
                u = u + near
                near = E8E6[int(np.argmin(((E8E6 + u) ** 2).sum(1)))]
            best.append((u, round(u @ u / 2, 8), [round(x, 6) for x in tr]))
    # keep u with order * u in the root lattice (the others differ by the centre of E6)
    good = [b for b in best if abs(b[1] - float(energy)) < 1e-6
            and abs((order * b[0] @ DUAL6.T) - np.round(order * b[0] @ DUAL6.T)).max() < 1e-6]
    return good, want


# ---------- the element g inside one E8, and diagonal matrices of its SU(6) ----------
# extended E8 diagram: -HIGH - a8 - a7 - a6 - a5 - a4(mark 6); a3, a1 form SU(3); a2 is SU(2)
V8 = DUAL8[3] / 6
CHAIN = np.array([-HIGH, S8[7], S8[6], S8[5], S8[4]])
assert np.allclose(CHAIN @ CHAIN.T, 2 * np.eye(5) - np.eye(5, k=1) - np.eye(5, k=-1))


def su6_diag(exps):
    """Vector of diag(w^e1..w^e6), w = exp(2 pi i/3), in the SU(6) of one block."""
    x = [Fr(e, 3) for e in exps]
    x[-1] -= sum(x)
    d = np.array([float(x[i] - x[i + 1]) for i in range(5)])
    return d @ np.linalg.pinv(CHAIN).T


def shell(lat, s, top=2.0):
    """Shifted vectors lat + s with norm <= top; the shift is first brought close to the origin."""
    red = s.copy()
    while True:
        c = lat - red
        n = (c**2).sum(1)
        i = int(np.argmin(n))
        if n[i] > red @ red - 1e-9:
            break
        red = red - lat[i]
    y = lat + red
    n = (y**2).sum(1)
    k = n <= top + 1e-7
    return y[k], n[k]




def e6_star_shell(s, top=2.0):
    """Vectors of E6* + s with their class."""
    red = s.copy()
    while True:  # reduce with roots only: the class does not move
        n = ((E8E6 - red) ** 2).sum(1)
        i = int(np.argmin(n))
        if n[i] > red @ red - 1e-9:
            break
        red = red - E8E6[i]
    y = E6BIG[0] + red  # norm up to (sqrt 2 + sqrt(4/3))^2 = 6.6 is needed; E6BIG goes up to 8
    n = (y**2).sum(1)
    k = n <= top + 1e-5
    return y[k], n[k], E6BIG[1][k]


def spinors(shift):
    """r + shift with r in one spinor class of SO(8) and norm <= 1."""
    axes = []
    for a in shift:
        c = np.arange(np.floor(-a) - 2.5, np.floor(-a) + 4) + a
        axes.append(c[abs(c) <= 1 + 1e-7])
    out = []
    for x in itertools.product(*axes):
        n = sum(t * t for t in x)
        r = np.array(x) - shift
        if n <= 1 + 1e-7 and int(round(r.sum())) % 2 == 0:
            out.append(x)
    return np.array(out).reshape(-1, 4)


def string(turn, order, u, V=None, H=None, n=0):
    """All charged massless states: dict with gauge roots and the left-handed chiral fields."""
    V = V if V is not None else (V8, V8, np.zeros(8))
    v = np.array([0, turn[0], turn[1], -turn[2]], float) / order
    G2 = sum(x @ x for x in V) - u @ u - v @ v
    hs = [0] if H is None else [0, 1, 2]
    H = H if H is not None else (np.zeros(8),) * 3
    H2 = sum(x @ x for x in H)
    GH = sum(x @ y for x, y in zip(V, H, strict=False))
    match = (order * G2 / 2, 3 * H2 / 2, min(order, 6) * GH)
    if any(abs(x - round(x)) > 1e-6 for x in match):
        return None
    roots, fields, plus = [], Counter(), Counter()
    for k in range(order):
        # right states of energy zero, spinors
        rs = spinors(k * v)
        y, yn, yc = e6_star_shell(k * u, 1.0)
        right = []
        for r in rs:
            m = abs(yn + r @ r - 1) < 1e-6
            right += [(r, a, c) for a, c in zip(y[m], yc[m], strict=False)]
        for m in (hs if right else []):
            A = [shell(E8V, k * V[i] + m * H[i]) for i in (0, 1)]
            z, zn, zc = e6_star_shell(k * V[2] + m * H[2])
            g1 = A[0][0] @ V[0]
            g2 = A[1][0] @ V[1]
            g3 = z @ V[2]
            h1, h2, h3 = A[0][0] @ H[0], A[1][0] @ H[1], z @ H[2]
            by = {}
            for i, x in enumerate(np.round(A[1][1], 6)):
                by.setdefault(x, []).append(i)
            for i, a in enumerate(A[0][1]):
                for j, b in enumerate(zn):
                    idx = [q for x, qq in by.items() if abs(a + b + x - 2) < 1e-5 for q in qq]
                    if not idx:
                        continue
                    idx = np.array(idx)
                    pg = g1[i] + g3[j] + g2[idx] - k * G2 / 2 + m * n / 3
                    ph = h1[i] + h3[j] + h2[idx] - m * H2 / 2 - k * GH - k * n / 3
                    ok = abs(ph - np.round(ph)) < 1e-6 if len(hs) > 1 else np.ones(len(idx), bool)
                    for r, yy, cc in right:
                        if cc != zc[j]:
                            continue
                        q = pg - yy @ u - r @ v
                        good = idx[ok & (abs(q - np.round(q)) < 1e-6)]
                        gaugino = abs(yy).max() < 1e-6 and abs(abs(r) - 0.5).max() < 1e-6 and abs(
                            r[1:] - r[1]).max() < 1e-6
                        for t in good:
                            p = tuple(np.round(np.concatenate([A[0][0][i], A[1][0][t], z[j]]), 9) + 0.0)
                            if gaugino:
                                if r[0] > 0:
                                    roots.append(p)
                            elif r[0] < 0:
                                fields[(p, k, m)] += 1
                            else:
                                plus[p] += 1
    # both helicities: antiparticles must be the conjugates
    def short(t):
        return tuple(round(x, 5) + 0.0 for x in t)
    minus, other = Counter(), Counter()
    for (p, _, _), c in fields.items():
        minus[short(-x for x in p)] += c
    for p, c in plus.items():
        other[short(p)] += c
    assert minus == other, "CPT"
    # each supercharge doubles the gaugini: they must come once
    return {"roots": np.array(sorted(roots)), "fields": fields, "G2": G2, "GH": GH}


def right_theta(turn, order, u, top=3.0):
    """Right-moving momenta of the finished string, class by class of the left lattice, by level and by
    kind (the four classes o, v, s, c of SO(8), and spin component r0). V is order six, so the classes are k mod 6, the E6 label
    and the phase that the left side has to supply, in units of 1/6."""
    v = np.array([0, turn[0], turn[1], -turn[2]], float) / order
    G2 = 5 / 3 - u @ u - v @ v
    big = E6BIG
    out = Counter()
    whole = [np.array(x) for x in itertools.product(range(-3, 4), repeat=4)]
    half = [np.array(x) + 0.5 for x in itertools.product(range(-4, 4), repeat=4)]
    kinds = {"o": [x for x in whole if x.sum() % 2 == 0], "v": [x for x in whole if x.sum() % 2],
             "s": [x for x in half if round(x.sum()) % 2 == 0], "c": [x for x in half if round(x.sum()) % 2]}
    for k in range(order):
        kk = k if k <= order // 2 else k - order
        red = kk * u
        while True:
            j = int(np.argmin(((E8E6 + red) ** 2).sum(1)))
            if ((E8E6[j] + red) ** 2).sum() > red @ red - 1e-9:
                break
            red = red + E8E6[j]
        kv = kk * v
        sh = np.round(kv)
        if sh.sum() % 2:
            sh[0] += 1
        y = big[0] + red
        yn = (y**2).sum(1)
        for kind, rr in kinds.items():
            for r in rr:
                z = r + kv - sh
                m = np.where(yn + z @ z <= top + 1e-3)[0]
                if not len(m):
                    continue
                lev = np.round(12 * (yn[m] + z @ z - 1)).astype(int)
                # phase the left side needs; the reference k G^2/2 uses the true k
                q = y[m] @ u + z @ v + kk * G2 / 2
                f = np.round(12 * q).astype(int)
                assert abs(12 * q - f).max() < 1e-3
                for a, b, c in zip(lev, f % 12, big[1][m], strict=False):
                    if b % 2:  # the left side only supplies multiples of 1/6
                        continue
                    out[(k % 6, int(c), int(b), int(a), kind, abs(float(z[0])))] += 1
    return out


def e6_big(top=6):
    """E6* vectors up to norm 6, from integer combinations."""
    gens = E6V[(E6V**2).sum(1) < 1.4]
    gens = gens[(gens**2).sum(1) > 0.1]
    seen, front = {tuple(np.zeros(8)): 0}, [np.zeros(8)]
    lab = E6C[[int(np.argmin(((E6V - g) ** 2).sum(1))) for g in gens]]
    while front:
        nxt = []
        for x in front:
            cx = seen[tuple(np.round(x, 6) + 0.0)]
            for y, l in zip(x + gens, lab, strict=False):
                if y @ y <= top + 1e-3:
                    t = tuple(np.round(y, 6) + 0.0)
                    if t not in seen:
                        seen[t] = (cx + int(l)) % 3
                        nxt.append(y)
        front = nxt
    v = np.array(list(seen))
    coord = np.round(v @ S6.T)  # Dynkin labels are integers: this removes the accumulated rounding
    return coord @ DUAL6, np.array(list(seen.values()))


E6BIG = e6_big(8)


def net_of(fields):
    tot = Counter()
    name = {}
    for (p, _, _), c in fields.items():
        q = tuple(round(x, 5) + 0.0 for x in p)
        name[q] = p
        tot[q] += c
    out = {}
    for q, c in tot.items():
        p, d = name[q], c - tot.get(tuple(-x + 0.0 for x in q), 0)
        if d > 0:
            out[p] = d
    return out, sum(tot.values())


def anomaly(net):
    """Cubic anomaly as a polynomial: sum (x.P)^3 = C (x.x)(x.A), A = sum P. Returns |A|, residual, C."""
    P = np.array(list(net))
    c = np.array(list(net.values()), float)
    A = c @ P
    x = np.random.default_rng(5).normal(size=(400, P.shape[1]))
    # the left torus: 8 + 8 + 6; the third block lives in the span of E6
    pr = np.linalg.pinv(S6) @ S6
    x[:, 16:] = x[:, 16:] @ pr
    cub = (x @ P.T) ** 3 @ c
    gs = (x * x).sum(1) * (x @ A)
    C = (cub @ gs) / (gs @ gs) if gs @ gs > 1e-6 else 0.0
    return float(np.linalg.norm(A)), float(abs(cub - C * gs).max()), float(C)


# ---------- readings: colour, weak force, W ----------
def dominant(x, simple):
    return bool((simple @ x > -1e-7).all()) if len(simple) else True


def stab(roots, x):
    return roots[abs(roots @ x) < 1e-7] if len(roots) else roots


def w_list(H, roots):
    """Representatives of W under the Weyl group of the final forces. W must be integer on every
    state, so W.G and W.H are whole and W is in E8 + E8 + E6 (or in a sector of h alone)."""
    s = simple_of(roots)
    lists = []
    hs = [0] if H is None else [0, 1, 2]
    for m in hs:
        sh = [np.zeros(8)] * 3 if H is None else [m * x for x in H]
        a, an = shell(E8V, sh[0], 4.0)
        b, bn = shell(E8V, sh[1], 4.0)
        c, cn = shell(E8E6, sh[2], 4.0)
        # dominance block by block is checked at the end, products first
        for i in range(len(a)):
            for j in range(len(c)):
                rest = 4 - an[i] - cn[j]
                if rest < -1e-6:
                    continue
                for t in np.where(abs(bn - rest) < 1e-6)[0]:
                    lists.append((m, np.concatenate([a[i], b[t], c[j]])))
            if len(lists) > 400000:
                lists = [(q, w) for q, w in lists if dominant(w, s)]
    return [w for _, w in lists if dominant(w, s)]


def readings(net_all, roots, W, levels=((1, 1), (2, 2), (1, 2), (2, 1))):
    """All choices of colour and weak force with hypercharge Y = W - colour part - weak part, up to the
    Weyl group: each vector is taken dominant for what the previous ones leave."""
    r0 = stab(roots, W)
    out = []

    def pick(cond, st):
        c = roots[cond]
        s = simple_of(st)
        return [x for x in c if dominant(x, s)]

    lab = roots @ W

    def colours(level):
        if level == 1:
            for a1 in pick(abs(lab - 1) < 1e-6, r0):
                s1 = stab(r0, a1)
                for a2 in pick((abs(lab) < 1e-6) & (abs(roots @ a1 + 1) < 1e-6), s1):
                    yield (a1, a2), (a1, a2), stab(s1, a2)
        else:
            # the diagonal force commutes with Y only if W reads (1, 0) on each copy
            for a1 in pick(abs(lab - 1) < 1e-6, r0):
                s1 = stab(r0, a1)
                for a2 in pick((abs(lab) < 1e-6) & (abs(roots @ a1 + 1) < 1e-6), s1):
                    s2 = stab(s1, a2)
                    perp = (abs(roots @ a1) < 1e-6) & (abs(roots @ a2) < 1e-6)
                    for c1 in pick((abs(lab - 1) < 1e-6) & perp, s2):
                        s3 = stab(s2, c1)
                        for c2 in pick((abs(lab) < 1e-6) & perp & (abs(roots @ c1 + 1) < 1e-6), s3):
                            yield (a1 + c1, a2 + c2), (a1, a2, c1, c2), stab(s3, c2)

    def weaks(level, used, st):
        perp = np.ones(len(roots), bool)
        for q in used:
            perp &= abs(roots @ q) < 1e-6
        if level == 1:
            for b in pick((abs(lab - 1) < 1e-6) & perp, st):
                yield b, (b,)
        else:
            for b in pick((abs(lab - 1) < 1e-6) & perp, st):
                s1 = stab(st, b)
                for d in pick((abs(lab - 1) < 1e-6) & perp & (abs(roots @ b) < 1e-6), s1):
                    yield b + d, (b, d)

    P, mult = net_all
    PW = P @ W
    if abs(PW - np.round(PW)).max() > 1e-6:
        return out
    for lc, lw in levels:
        for (t1, t2), used, st in colours(lc):
            l1, l2 = P @ t1, P @ t2
            for b, _ub in weaks(lw, used, st):
                lb = P @ b
                col = (2 * t1 + t2) / 3  # colour part of W: label (1, 0)
                wk = b / 2
                Y = W - col - wk
                y6 = np.round(6 * (P @ Y)).astype(int)
                lab3 = np.round(np.stack([l1, l2, lb], 1)).astype(int)
                # characters: peel highest weights
                cnt = Counter()
                for q, yy, c in zip(lab3, y6, mult, strict=False):
                    cnt[(*q.tolist(), int(yy))] += int(c)
                mul = peel(cnt)
                out.append((lc, lw, Fr(round(2 * float(Y @ Y) * 6), 6), mul, (W, t1, t2, b, Y)))
    return out


SU3 = {}


def su3_weights(p, q):
    """Weights of the SU(3) irrep (p, q) as Dynkin labels with multiplicity."""
    if (p, q) not in SU3:
        w = Counter()

        def tri(a, b):
            c = Counter()
            for i in range(a + 1):
                for j in range(a - i + 1):
                    k = a - i - j
                    for i2 in range(b + 1):
                        for j2 in range(b - i2 + 1):
                            k2 = b - i2 - j2
                            e = (i - i2, j - j2, k - k2)
                            c[(e[0] - e[1], e[1] - e[2])] += 1
            return c

        w = tri(p, q)
        if p and q:
            w.subtract(tri(p - 1, q - 1))
        SU3[(p, q)] = {k: v for k, v in w.items() if v}
    return SU3[(p, q)]


def peel(cnt):
    """Signed multiplicities of SU(3) x SU(2) x Y irreps from signed weight counts."""
    cnt = {k: v for k, v in cnt.items() if v}
    out = {}
    while cnt:
        top = max(cnt, key=lambda k: (k[0] + k[1] + k[2], k[0], k[2], k[3]))
        p, q, s, y = top
        c = cnt[top]
        assert p >= 0 and q >= 0 and s >= 0, top
        out[top] = c
        for (a, b), m in su3_weights(p, q).items():
            for t in range(-s, s + 1, 2):
                k = (a, b, t, y)
                z = cnt.get(k, 0) - c * m
                if z:
                    cnt[k] = z
                else:
                    cnt.pop(k, None)
    return out


# W carries colour label (1, 0); whole W then makes the quark doublet with 6Y = 1 a (0, 1) of colour
SM = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 0, 1, -3): "L", (0, 0, 0, 6): "e"}


def net_reps(mul):
    """Net chirality per representation. The label of colour in W is (1,0), so Q has 6Y = 1 when W is
    whole; the overall sign of Y with respect to the conjugate reading is allowed."""
    out = {}
    for (p, q, s, y), c in mul.items():
        d = c - mul.get((q, p, s, -y), 0)
        if d > 0:
            out[(p, q, s, y)] = d
    return out


def families(net):
    """n if the net content is exactly n complete families (either sign), else None."""
    for sign in (1, -1):
        got = {}
        for (p, q, s, y), c in net.items():
            k = (p, q, s, y) if sign == 1 else (q, p, s, -y)
            if k == (0, 0, 0, 0):
                continue
            got[SM.get(k, k)] = c
        if set(got) == {"Q", "u", "d", "L", "e"} and len(set(got.values())) == 1:
            return got["Q"]
    return 0 if not {k for k in net if k != (0, 0, 0, 0)} else None


def survey(st, H=None, levels=((1, 1), (2, 2), (1, 2), (2, 1))):
    """All readings with W^2 = 4. Families, levels, and the content of three-family ones."""
    roots = st["roots"]
    tot = Counter()
    for (p, _, _), c in st["fields"].items():
        tot[p] += c
    P = np.array(list(tot))
    mult = np.array(list(tot.values()))
    res, sample = Counter(), {}
    ws = [w for w in w_list(H, roots) if abs(P @ w - np.round(P @ w)).max() < 1e-6
          and abs(roots @ w - np.round(roots @ w)).max() < 1e-6]
    for w in ws:
        for lc, lw, ky, mul, dat in readings((P, mult), roots, w, levels):
            f = families(net_reps(mul))
            key = (lc, lw, str(ky), f)
            res[key] += 1
            if f:
                sample.setdefault(key, []).append((mul, dat))
    return len(ws), res, sample


def describe(st):
    net, total = net_of(st["fields"])
    a = anomaly(net)
    comp = components(st["roots"])
    rank = sum(int(np.linalg.matrix_rank(st["roots"][:, s], tol=1e-6)) for s in (slice(0, 8), slice(8, 16), slice(16, 24)))
    return {"group": comp, "u1": 22 - np.linalg.matrix_rank(st["roots"], tol=1e-6).item(), "rank_by_block": rank,
            "chiral": total, "net": sum(net.values()), "A": round(a[0], 6), "residual": round(a[1], 6),
            "C": round(a[2], 6), "sectors": dict(sorted(Counter(k for (_, k, _), c in st["fields"].items()
                                                                for _ in range(c)).items()))}


def left_vacua(H, n, V=None):
    """Lowest left energy in the sectors k = 0..5 among the momenta that h keeps (any l)."""
    V = V if V is not None else (V8, V8, np.zeros(8))
    H = H if H is not None else (np.zeros(8),) * 3
    GH = sum(x @ y for x, y in zip(V, H, strict=False))
    H2 = sum(x @ x for x in H)
    out = []
    for k in range(6):
        best = 9.0
        for m in (0, 1, 2) if H2 else (0,):
            a, an = shell(E8V, k * V[0] + m * H[0])
            b, bn = shell(E8V, k * V[1] + m * H[1])
            c, cn, _ = e6_star_shell(k * V[2] + m * H[2])
            pa = {(round(x, 5), round(y % 1, 5) % 1) for x, y in zip(an, a @ H[0], strict=False)}
            pb = {(round(x, 5), round(y % 1, 5) % 1) for x, y in zip(bn, b @ H[1], strict=False)}
            pc = {(round(x, 5), round(y % 1, 5) % 1) for x, y in zip(cn, c @ H[2], strict=False)}
            for (x, p), (y, q), (z, r) in itertools.product(pa, pb, pc):
                ph = p + q + r - m * H2 / 2 - k * GH - k * n / 3
                if abs(ph - round(ph)) < 1e-4:
                    best = min(best, x + y + z)
        out.append(round(best / 2 - 1, 4))
    return out


def content(st, dat, lc, lw):
    """Quark doublets of a reading by sector (twist k) and all Standard Model fields: (fields, mirrors)."""
    _, t1, t2, b, Y = dat
    names = {"Q": (0, 1, 1, 1), "u": (1, 0, 0, -4), "d": (1, 0, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6)}
    by, reps = {}, {}
    for (p, k, _), c in st["fields"].items():
        x = np.array(p)
        key = (*(int(round(x @ q)) for q in (t1, t2, b)), int(round(6 * x @ Y)))
        by.setdefault(k, Counter())[key] += c
    for k, cnt in by.items():
        for r, c in peel(cnt).items():
            reps.setdefault(r, Counter())[k] += c
    out = {}
    for f, (p, q, s, y) in names.items():
        x, z = reps.get((p, q, s, y), Counter()), reps.get((q, p, s, -y), Counter())
        if f == "Q":
            sign = 1 if sum(x.values()) > sum(z.values()) else -1
        if sign < 0:
            x, z = z, x
        out[f] = (dict(x), dict(z)) if f == "Q" else (sum(x.values()), sum(z.values()))
    known = {v for v in names.values()} | {(q, p, s, -y) for p, q, s, y in names.values()} | {(0, 0, 0, 0)}
    out["other"] = sum(sum(c.values()) for r, c in reps.items() if r not in known)
    return out


def main():
    u = turn_shift((1, 1, 2), 6)[0][0][0]
    _, m = marks6()
    ones = [i for i in range(6) if m[i] == 1]
    d1, d2 = su6_diag((0, 1, 1, 1, 1, 2)), su6_diag((1, 1, 1, 2, 2, 2))
    models = {"g": (None, 0), "M48": ((d1, d2, (DUAL6[ones[0]] + DUAL6[ones[1]]) / 3), 1),
              "M49": ((d2, d2, DUAL6[list(m).index(3)] / 3), 0)}
    out = {}
    for name, (H, n) in models.items():
        st = string((1, 1, 2), 6, u, H=H, n=n)
        d = describe(st)
        d["left_vacua"] = left_vacua(H, n)
        nw, res, sample = survey(st, H)
        d["W classes"] = nw
        d["readings"] = [[*map(str, k), v] for k, v in sorted(res.items(), key=str)]
        shapes = Counter()
        for key, lst in sample.items():
            if key[3] == 3:
                for _, dat in lst:
                    shapes[str((key[:3], content(st, dat, key[0], key[1])))] += 1
        d["three"] = sorted(shapes.items(), key=lambda x: -x[1])
        out[name] = d
        print(name, {k: v for k, v in d.items() if k != "three"}, flush=True)
        for s, c in d["three"]:
            if "'17/3'" in s and name == "M48" or "'10/3'" in s and name == "M49" and "}, {})" in s:
                print("   ", c, s, flush=True)
    if len(sys.argv) > 1:
        json.dump(out, open(sys.argv[1], "w"), indent=0)


if __name__ == "__main__":
    main()
