# ruff: noqa: E501
"""28:666 with an unbroken W -> -W symmetry F t (t any gauge or label element): what it can leave, at any order of the group.

1. Trialities: for each kept triality, linear programme "D = 0 (Cartan), vevs neutral under the triality, and equal total weight in every
   gauge multiplet and in its image under F" (necessary for a vev invariant under F times any gauge or right-moving element). An exact
   rational certificate is printed when it has no solution.
2. mu: unknown phases of F t on the labels, exact linear equations mod 1. Conditions: a colour tie and a weak tie are invariant; three light Q
   with one phase, the same for u, d, e, L; every other coloured pair and e pair has an allowed mass; cubic-type Yukawa sums for Q u Hu, Q d Hd, L e Hd.
   Then the phases of H_u and H_d (net content of L) and whether H_u H_d is allowed.
Run: PYTHONPATH=<repo>/src:. python FILE triality | mu [seconds]
"""

import itertools
import math
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import det192_filters_fields as ff
import numpy as np
from det192_filters_fields import bar
from m8_common import M8
from scipy.optimize import linprog

H = Fr(1, 2)


def certificate(a, t):
    """y integer with a y >= 0 on every row and t.y > 0, exactly; or None."""
    s = np.abs(t).max()
    z = linprog(-t / s, A_ub=-a, b_ub=np.zeros(len(a)), bounds=[(-1, 1)] * len(t), method="highs")
    for d in (12, 60, 5040, 10**6):
        y = [Fr(float(v)).limit_denominator(d) for v in z.x]
        k = math.lcm(*(v.denominator for v in y))
        y = np.array([int(v * k) for v in y], dtype=object)
        if (np.round(a).astype(int).astype(object) @ y >= 0).all() and sum(np.round(t).astype(int).astype(object) * y) > 0:
            return y
    return None


def triality(m, img):
    f = m.f
    p = np.round(36 * f.p @ basis22().T).astype(int)                       # integer charges
    one = sorted({s for i in m.g.one for s in m.g.states[i]})
    mult = defaultdict(list)
    for i, k in enumerate(f.mult):
        mult[k].append(i)
    key = {k: (int(f.k[v[0]]), tuple(sorted(map(tuple, p[v].tolist())))) for k, v in mult.items()}
    num = {k: n for n, k in enumerate(sorted(set(key.values())))}
    c = np.array([num[key[k]] for k in f.mult])
    im = dict(zip(c.tolist(), c[img].tolist(), strict=True))
    assert all(im[c[i]] == c[img[i]] for i in range(len(c)))
    print("gauge multiplet types", len(num), "moved by F", sum(a != b for a, b in im.items()))
    t = p.sum(0)
    pairs = [(a, b) for a, b in im.items() if a < b]
    for z in [None, *m.kept]:
        ph = m.phases(z, m.lab) if z else np.zeros(len(p), int)
        on = [i for i in one if ph[i] == 0]
        a = np.array([[*p[i], *(int(c[i] == u) - int(c[i] == v) for u, v in pairs)] for i in on], float)
        tt = np.r_[t, np.zeros(len(pairs))].astype(float)
        y0, y1 = certificate(a[:, :22], tt[:22]), certificate(a, tt)
        print("triality" if z else "no triality", z and {k: v for k, v in z["charges"].items() if v}, "states on", len(on),
              "| D = 0 excluded:", y0 is not None, "| with F:", y1 is not None, "" if y1 is None else f"certificate max entry {max(map(abs, y1))}")


def equivalences(m, img):
    """Orbits of the kept trialities, modulo hypercharge, under the hidden Weyl reflections, F and complex conjugation."""
    f = m.f
    key = {(*np.round(f.p[i], 3).tolist(), *np.round(f.pr[i], 3).tolist(), *f.r[i].tolist()): i for i in range(len(f.p))}
    key = {tuple(v + 0. for v in k): i for k, i in key.items()}
    sm, moves = np.vstack([f.halves, f.y]), [np.asarray(img)]
    for a in f.roots:
        if np.abs(sm @ a).max() < 1e-5:
            q = f.p - np.outer(f.p @ a, a)
            moves.append(np.array([key[tuple(v + 0. for v in (*np.round(q[i], 3).tolist(), *np.round(f.pr[i], 3).tolist(), *f.r[i].tolist()))] for i in range(len(q))]))
    y = np.round(6 * f.p @ f.y).astype(int)
    ph = [m.phases(z, m.lab) for z in m.kept]
    lab = list(range(len(ph)))
    for i, a in enumerate(ph):
        for b in [-a, *(a[v] for v in moves)]:
            for j, c in enumerate(ph):
                if any(((b - c - k * y) % 3 == 0).all() for k in range(3)):
                    lab = [lab[i] if v == lab[j] else v for v in lab]
    print("classes of the kept trialities:", lab, "| D = 0 possible:", [z["D"] for z in m.kept])


def basis22():
    lift = ff.iy.Hit.lift
    return (lift.big @ lift.proj22) * ff.iy.FLAT


class System:
    """Equations r.y = v mod 1, integer rows, echelon form over the integers."""

    def __init__(self, rows=None):
        self.rows = dict(rows or {})

    def add(self, r, v):
        """New system or None when there is no solution."""
        rows, r, new = self.rows, list(map(int, r)), None
        for j in range(len(r)):
            if not r[j]:
                continue
            s = (new or rows).get(j)
            if s is None:
                new = dict(new or rows)
                new[j] = (r, v % 1)
                return System(new)
            p, u = list(s[0]), s[1]
            if r[j] % p[j] == 0:
                q = r[j] // p[j]
                r, v = [a - q * b for a, b in zip(r, p, strict=True)], v - q * u
                continue
            new = dict(new or rows)
            while r[j]:
                q = p[j] // r[j]
                p, u, r, v = r, v, [a - q * b for a, b in zip(p, r, strict=True)], u - q * v
            new[j] = (p, u % 1)
        if v % 1:
            return None
        return System(new) if new else self

    def holds(self, r, v):
        """True (always), False (never) or None (free)."""
        s = self.add(r, v)
        return False if s is None else True if s is self else None


class Extended:
    """Multiplets with phase = row.y + const under F t, y on the coinvariants of the label group."""

    def __init__(self, m, iso):
        g, img, xi = m.g, iso["img"], iso["xi"]
        rel = [(m.lab[i] - m.lab[img[i]]).tolist() for i in range(len(img))]
        rel = [r for r in rel if any(r)] + [[3] + [0] * 16]
        d, v = ff.smith(rel, 17)
        keep = [j for j, t in enumerate(d) if t != 1]
        self.div = [d[j] for j in keep]
        v = np.array(v, dtype=object)[:, keep]

        def to(x):
            return [int(t) for t in np.array([int(a) for a in x], dtype=object) @ v]
        self.w, self.cw = to(m.w), H
        self.fields, done = [], set()
        for i, st in enumerate(g.states):
            if i in done:
                continue
            j = next(j for j, s in enumerate(g.states) if g.type[j] == g.type[i] and img[st[0]] in s)
            c = {(xi[s] + xi[img[s]]) % 1 for s in st}
            assert len(c) == 1 and g.n[i] == 1
            if j == i:
                one = {xi[s] for s in st if img[s] == s}
                assert len(one) == 1, one
                self.fields.append((g.type[i], to(m.x[i]), one.pop(), (i,)))
            else:
                done.add(j)
                h = c.pop() / 2
                self.fields += [(g.type[i], to(m.x[i]), (h + e) % 1, (i, j)) for e in (Fr(0), H)]
        # eaten multiplets: a virtual partner with phase W - phase
        self.eaten, xr = [], iso["xi root"]
        assert (m.f.roots @ np.eye(22) == m.f.roots).all()
        for t, k in zip(g.et, g.ex, strict=True):
            c = {xr[r] for r in range(len(xr)) if [int(a) % 3 if q == 0 else int(a) for q, a in enumerate(m.rlab[r])] == [int(a) for a in k]}
            if not any(map(int, k)):
                c = {Fr(0)}
            assert len(c) == 1, (t, c)
            c = c.pop()
            self.eaten.append((bar(t), [a - b for a, b in zip(self.w, to(k), strict=True)], (self.cw - c) % 1, ("eaten",)))
        self.start = System()
        for j, t in enumerate(self.div):
            if t:
                self.start = self.start.add([t * (q == j) for q in range(len(self.div))], Fr(0))

    def pair(self, s, *fs):
        """The sum of the phases is that of W: new system or None."""
        return s.add([sum(c) - w for *c, w in zip(*(f[1] for f in fs), self.w, strict=True)], self.cw - sum(f[2] for f in fs))

    def same(self, s, a, b):
        return s.add([p - q for p, q in zip(a[1], b[1], strict=True)], b[2] - a[2])


def mu(m, iso, seconds):
    x = Extended(m, iso)
    nm = {v: k for k, v in ff.KIND.items()}
    print("coinvariants", x.div, "W", x.w, x.cw)
    allf = x.fields + x.eaten
    by = {t: [f for f in allf if f[0] == t] for t in {f[0] for f in allf}}
    co, we = m.f.halves[:4], m.f.halves[4:]
    st = m.g.states
    ties = {"colour": [], "weak": []}
    for f in by[nm["1"]]:
        p = m.f.p[st[f[3][0]]]
        if np.abs(p @ co.T).max() > .5 and np.abs(p @ we.T).max() < .1:
            ties["colour"].append(f)
        if np.abs(p @ we.T).max() > .1 and np.abs(p @ co.T).max() < .1:
            ties["weak"].append(f)
    print("ties", {k: [f[3] for f in v] for k, v in ties.items()}, "eaten", Counter(str(f[0]) for f in x.eaten))
    octet = by[1, 1, 0, 0]
    t0, stat, sols = time.time(), Counter(), []

    memo = set()

    def match(s, left, right, then, tag=None):
        """Every field of `right` gets a partner in `left`; the rest is given to `then`."""
        stat["nodes"] += 1
        if time.time() - t0 > seconds:
            stat["out of time"] = 1
            return
        if not right:
            then(s, left)
            return
        k = (tag, key(s), tuple(sorted((tuple(f[1]), f[2]) for f in left)), tuple(sorted((tuple(f[1]), f[2]) for f in right)))
        if k in memo:
            stat["repeated"] += 1
            return
        memo.add(k)
        best = None
        for q, r in enumerate(right):
            opt = [(i, n) for i, f in enumerate(left) if (n := x.pair(s, f, r)) is not None]
            if best is None or len(opt) < len(best[1]):
                best = q, opt
            if not opt:
                return
        q, opt = best
        seen = set()
        for i, n in opt:
            k = (tuple(left[i][1]), left[i][2])
            if k in seen:
                continue
            seen.add(k)
            match(n, left[:i] + left[i + 1:], right[:q] + right[q + 1:], then, tag)

    def alike(s, fs):
        for f in fs[1:]:
            s = s and x.same(s, fs[0], f)
        return s

    def light(t, s, then):
        """Three light fields of one phase, all the others paired."""
        left, right = by[t], by[bar(t)]
        for c in itertools.combinations(range(len(left)), 3):
            n = alike(s, [left[i] for i in c])
            if n:
                match(n, [f for i, f in enumerate(left) if i not in c], right, lambda z, rest, c=c: rest == [] and then(z, left[c[0]]), (t, tuple(left[c[0]][1]), left[c[0]][2]))
    stage = Counter()

    def key(s):
        return tuple(sorted((j, tuple(r[0]), r[1]) for j, r in s.rows.items()))
    for a, b in itertools.product(ties["colour"], ties["weak"]):
        s = x.start.add(a[1], -a[2])
        s = s and s.add(b[1], -b[2])
        if s is None:
            continue
        stage["ties"] += 1

        def q_done(s, q):
            k = ("Q", key(s), tuple(q[1]), q[2])
            if k in memo:
                return
            memo.add(k)
            stage["Q"] += 1
            light(nm["u"], s, lambda z, u: u_done(z, q, u))

        def u_done(s, q, u):
            k = ("u", key(s))
            if k in memo:
                return
            memo.add(k)
            stage["Q, u"] += 1
            light(nm["d"], s, lambda z, d: d_done(z, q, u, d))

        def d_done(s, q, u, d):
            k = ("d", key(s))
            if k in memo:
                return
            memo.add(k)
            stage["Q, u, d"] += 1
            light(nm["e"], s, lambda z, e: e_done(z, q, u, d, e))

        def e_done(s, q, u, d, e):
            k = ("e", key(s))
            if k in memo:
                return
            memo.add(k)
            stage["Q, u, d, e"] += 1
            hu = (bar(nm["L"]), [w - a - b for w, a, b in zip(x.w, q[1], u[1], strict=True)], (x.cw - q[2] - u[2]) % 1)
            hd = (nm["L"], [w - a - b for w, a, b in zip(x.w, q[1], d[1], strict=True)], (x.cw - q[2] - d[2]) % 1)
            le = (nm["L"], [w - a - b for w, a, b in zip(x.w, e[1], hd[1], strict=True)], (x.cw - e[2] - hd[2]) % 1)
            # H_u, H_d and three leptons are light: they must be among the fields, the rest pairs
            for i, f in enumerate(by[bar(nm["L"])]):
                n = x.same(s, f, hu)
                if n is None:
                    continue
                for h in by[nm["L"]]:
                    n2 = x.same(n, h, hd)
                    if n2 is None:
                        continue
                    rest = [z for z in by[nm["L"]] if z is not h]
                    for c in itertools.combinations(range(len(rest)), 3):
                        n3 = n2
                        for z in c:
                            n3 = n3 and x.same(n3, rest[z], le)
                        if n3:
                            match(n3, [z for q2, z in enumerate(rest) if q2 not in c], [z for q2, z in enumerate(by[bar(nm["L"])]) if q2 != i],
                                  lambda z, r, hu=hu, hd=hd: r == [] and found(z, q, u, d, e, hu, hd, le), "L")

        def found(s, *lt):
            k = ("f", key(s))
            if k in memo:
                return
            memo.add(k)
            q, u, d, e, hu, hd, le = lt
            r = [a + b - w for a, b, w in zip(hu[1], hd[1], x.w, strict=True)]
            v = s.holds(r, x.cw - hu[2] - hd[2])
            sols.append((s, lt, v))
            stage["complete, mu " + {True: "allowed", False: "forbidden", None: "free"}[v]] += 1
        light(nm["Q"], s, q_done)
    print("octet twice", [x.pair(x.start, f, h) is not None for f in octet for h in octet])
    print(dict(stage), dict(stat), round(time.time() - t0), "s")
    return x, sols


if __name__ == "__main__":
    m = M8()
    iso = m.isometry()
    if sys.argv[1] == "triality":
        triality(m, np.array(iso["img"]))
        equivalences(m, iso["img"])
    else:
        mu(m, iso, float(sys.argv[2]))
