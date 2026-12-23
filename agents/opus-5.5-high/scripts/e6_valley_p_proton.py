"""Model P, proton: can neutral vevs give mass to the ten extra pairs and keep a symmetry that
forbids a baryon-number violating contact (QQQL, uude, QQu*e*, QLu*d*)? A lattice problem.

G = labels (charges, sectors, twisted-field numbers, picture parity) modulo the picture changes. A
product of fields is allowed at some order iff its label lies in the span of the labels of the vevs,
and the unbroken discrete symmetries are the characters of G that vanish on that span. A D-flat set
(sum w_i q_i = 0, w_i > 0; or = -Tr q if the anomalous D-term is cancelled) needs its fields
together, so inverses of the labels cost nothing. The light fields of a class are generic mixtures:
a class with more fields than bars keeps light fields with a component along each of its fields.

    python e6_valley_p_proton.py chars N            characters of order N on SM-neutral labels
    python e6_valley_p_proton.py check N            N random sets against e6_region_masses
    python e6_valley_p_proton.py search OP AN SEC   exact branch and bound for the contact OP

search: a node is (A, K), the largest D-flat set still open and the fields kept. If a light contact
is in span(A), one of the fields of a set C with the contact in span(K + C) must go: one branch per
field of C, plus one with C kept. A field without which no flat set in A has the kept fields and all
the masses is kept too. Cut if some pair stays massless in A, or if the contacts in
span(K) cannot all lose a leg to the pairs. AN = 0 or 1 (anomalous D-term).
"""

import itertools
import sys
import time
from collections import Counter, defaultdict

import e6_model_p as mp
import e6_region_masses as em
import numpy as np
from scipy.optimize import linprog

from strings4d import front_a3 as fa

LIGHT = ("Q", "u", "d", "L", "e")
PAIRS = ("d", "L", "e")


def hnf(rows):
    h, _, r = fa._int_row_reduce([[int(x) for x in row] for row in rows])
    return [[int(x) for x in y] for y in h[:r]]


def pivots(h):
    return [(next(i for i, t in enumerate(x) if t), x) for x in h]


def coordinates(rows, v):
    v, out = [int(x) for x in v], []
    for k, row in rows:
        assert v[k] % row[k] == 0
        c = v[k] // row[k]
        v = [a - c * b for a, b in zip(v, row, strict=True)]
        out.append(c)
    assert not any(v)
    return out


def smith(m):
    """(diagonal, column operations V) with m V = diagonal up to row operations."""
    m = [list(map(int, r)) for r in m]
    nr, nc, t = len(m), len(m[0]), 0
    v = [[int(i == j) for j in range(nc)] for i in range(nc)]
    while t < min(nr, nc):
        best = min(((abs(m[i][j]), i, j) for i in range(t, nr) for j in range(t, nc) if m[i][j]),
                   default=None)
        if best is None:
            break
        _, i, j = best
        m[t], m[i] = m[i], m[t]
        for r in (*m, *v):
            r[t], r[j] = r[j], r[t]
        done = True
        for i in range(t + 1, nr):
            k = m[i][t] // m[t][t]
            m[i] = [a - k * b for a, b in zip(m[i], m[t], strict=True)]
            done &= not m[i][t]
        for j in range(t + 1, nc):
            k = m[t][j] // m[t][t]
            for r in (*m, *v):
                r[j] -= k * r[t]
            done &= not m[t][j]
        if done:
            bad = next((i for i in range(t + 1, nr) for x in m[i] if x % m[t][t]), None)
            if bad is None:
                t += 1
            else:
                m[t] = [a + b for a, b in zip(m[t], m[bad], strict=True)]
    return [abs(m[i][i]) if i < nr else 0 for i in range(nc)], np.array(v, dtype=object)


class Labels:
    """The SM-neutral part H of the label group as Z^r x torsion, with the labels in it of: the
    neutral chiral fields; field - reference field of its kind; bar + field; the contacts."""

    def __init__(self):
        self.m = m = mp.model("generic")
        self.fields = em.Vacuum(m, mp.NEED, bulk=True).fields
        self.pool = {}
        self.q, self.trace = np.array([m.S[i]["q"] for i in self.fields]), m.trace
        rel = [[*s, 0, 0, 1] for s in em.ym.SHIFT]
        rel += [[0] * 14 + [em.D * x for x in v] + [0] * 6 for v in em.P3]
        rel += [[0] * 23 + x for x in ([6, 0, 0], [0, 2, 0], [0, 0, 2])]

        def lab(x, n):
            return np.array([*map(int, x["L"]), int(x["a"]), int(x["al"]), n], dtype=object)
        f = [lab(x, 0) for x in m.F]
        hw, leg = m.f, em.matter(m)
        ref = {k: hw[k][0] for k in LIGHT}
        el = {("s", i): lab(m.S[i], 1) for i in self.fields}
        el["n"] = np.array([0] * 25 + [1], dtype=object)
        for k in LIGHT:
            el.update({(k, i): f[i] - f[ref[k]] for i in hw[k]})
        for k in PAIRS:                          # class of the field that pairs with the bar i
            el.update({(k + "b", i): -f[i] - f[ref[k]] - el["n"] for i in hw[k + "b"]})
        self.ops = {}
        for op, (*ks, s) in em.OPERATORS.items():
            sg = (1, 1, 1, 1) if s < 0 else (1, 1, -1, -1)
            self.ops[op] = ks, sg
            el["op", op] = self.contact(ks, sg, f, leg, ref)
        rows = pivots(hnf([*rel, *map(list, el.values())]))
        d, v = smith([coordinates(rows, r) for r in rel])
        keep = [i for i in range(len(d)) if d[i] != 1]
        self.mod = [d[i] for i in keep]
        self.at = {}
        for k, x in el.items():
            c = np.array(coordinates(rows, x), dtype=object) @ v
            self.at[k] = self.norm([c[i] for i in keep])

    def norm(self, v):
        return tuple(int(x) % d if d else int(x) for x, d in zip(v, self.mod, strict=True))

    def contact(self, ks, sg, f, leg, ref):
        """Label of the contact of the four reference multiplets, for weights that add up to zero.
        The weights of a multiplet are joined by the SM roots (q^2 = 1, level 2)."""
        m = self.m
        mult = {}
        for k in ks:
            r = m.F[ref[k]]
            todo, seen = [ref[k]], {ref[k]}
            while todo:
                a = todo.pop()
                for b in leg[k]:
                    d = m.F[a]["q"] - m.F[b]["q"]
                    step = (m.F[a]["col"] != m.F[b]["col"]) != (m.F[a]["t3"] != m.F[b]["t3"])
                    if b not in seen and m.F[b]["k"] == r["k"] and step and abs(
                            d @ m.gi @ d - 1) < 1e-6:
                        seen.add(b)
                        todo.append(b)
            mult[k] = sorted(seen)
        for c in itertools.product(*[mult[k] for k in ks]):
            col = sum(z * np.array(m.F[i]["col"]) for z, i in zip(sg, c, strict=True))
            if not col.any() and not sum(z * m.F[i]["t3"] for z, i in zip(sg, c, strict=True)):
                return sum(z * f[i] for z, i in zip(sg, c, strict=True))
        raise AssertionError

    def flat(self, sub, an=0):
        """The largest D-flat subset (indices in `fields`) of sub. The supports of the solutions
        found so far are kept: only the fields that they leave uncovered need a linear program."""
        sub = tuple(int(k) for k in sub)
        pool, a = self.pool.setdefault(an, set()), sum(1 << k for k in sub)
        on = 0
        for x in pool:
            if x & a == x:
                on |= x
        dead = 0
        while a & ~on & ~dead:
            c = np.array([-float((a & ~on & ~dead) >> k & 1) for k in sub])
            r = linprog(c, A_eq=self.q[list(sub)].T, b_eq=-an * self.trace / 24, bounds=(0, 9),
                        method="highs")
            if r.status:
                return ()
            x = sum(1 << k for k, w in zip(sub, r.x, strict=True) if w > 1e-7)
            if x & ~on:
                pool.add(x)
                on |= x
            else:
                dead = a & ~on
        return tuple(k for k in sub if on >> k & 1)


class Span:
    def __init__(self, g, ks):
        n = len(g.mod)
        tor = [[g.mod[i] if j == i else 0 for j in range(n)] for i in range(n) if g.mod[i]]
        self.h = pivots(hnf([*[g.at["s", g.fields[k]] for k in ks], *tor]))

    def red(self, v):
        for k, row in self.h:
            c = v[k] // row[k]
            if c:
                v = [a - c * b for a, b in zip(v, row, strict=True)]
        return tuple(v)

    def has(self, v):
        return not any(self.red(v))


def light(g, sp):
    """{kind: {field: (class, fields in it, bars in it)}}, or None if some pair stays massless."""
    out = {}
    for k in PAIRS:
        a = {i: sp.red(g.at[k, i]) for i in g.m.f[k]}
        b = Counter(sp.red(g.at[k + "b", i]) for i in g.m.f[k + "b"])
        c = Counter(a.values())
        if any(c[x] < y for x, y in b.items()):
            return None
        out[k] = {i: (x, c[x], b[x]) for i, x in a.items()}
    return out


def tables(g, order, chunk=100000):
    """Yields the characters of a given order that allow all the masses, as rows of values on the
    generators, with the residues of the light fields. Order 6 is built from orders 2 and 3."""
    n, at = order, {k: np.array(v) for k, v in g.at.items()}

    def table(chi, k):
        v = (np.array([at[k, i] for i in g.m.f[k]]) @ chi.T).T % n
        return (v[:, :, None] == np.arange(n)).sum(1)

    def source():
        if order == 6:
            two, three = (np.vstack([c for c, _ in tables(g, k)]) for k in (2, 3))
            total = len(two) * len(three)
            for start in range(0, total, chunk):
                k = np.arange(start, min(total, start + chunk))
                yield (3 * two[k // len(three)] + 4 * three[k % len(three)]) % 6
            return
        val = [[x for x in range(n) if x * d % n == 0] if d else range(n) for d in g.mod]
        total = int(np.prod([len(v) for v in val]))
        for start in range(0, total, chunk):
            k, cols = np.arange(start, min(total, start + chunk)), []
            for v in val:
                cols.append(np.array(v)[k % len(v)])
                k = k // len(v)
            yield np.stack(cols, 1)
    for chi in source():
        a, b = {}, {}
        for k in ("e", "d", "L"):                          # drop the bad ones as soon as possible
            a[k], b[k] = table(chi, k), table(chi, k + "b")
            ok = (b[k] <= a[k]).all(1)
            chi = chi[ok]
            a, b = ({x: y[ok] for x, y in z.items()} for z in (a, b))
        a |= {k: table(chi, k) for k in ("Q", "u")}
        yield chi, {k: a[k] > b.get(k, 0) for k in LIGHT}


def characters(g, order):
    """Characters of the given order that allow all the masses and forbid the contacts, and for
    each: do the D-flat vevs neutral under it give all the masses?"""
    n, at = order, {k: np.array(v) for k, v in g.at.items()}
    count, seen, result, t0 = Counter(), set(), Counter(), time.time()
    vev = np.array([at["s", i] for i in g.fields])
    for chi, on in tables(g, order):
        count["masses allowed"] += len(chi)
        some, every, r = np.zeros(len(chi), bool), np.ones(len(chi), bool), np.arange(len(chi))
        for op, (ks, sg) in g.ops.items():
            cur = np.zeros((len(chi), n), bool)
            cur[r, (chi @ at["op", op]) % n] = True
            for k, z in zip(ks, sg, strict=True):
                cur = np.any([on[k][:, [v]] & np.roll(cur, z * v, axis=1) for v in range(n)], 0)
            free = ~(cur[:, 0] | cur[r, -(chi @ at["n"]) % n])
            count["no " + op] += int(free.sum())
            some, every = some | free, every & free
        count["none of the four"] += int(every.sum())
        neutral = (vev @ chi[some].T).T % n == 0
        seen |= {x.tobytes() for x in np.unique(np.packbits(neutral, axis=1), axis=0)}
    for s in seen:
        s = np.flatnonzero(np.unpackbits(np.frombuffer(s, np.uint8))[:len(g.fields)])
        for an in (0, 1):
            fl = g.flat(s, an)
            result[f"AN = {an}: " + ("not flat" if not fl else "flat, no masses" if light(
                g, Span(g, fl)) is None else "FLAT WITH MASSES")] += 1
    print("order", n, dict(count), "| distinct neutral sets of the characters that forbid some "
          "contact", len(seen), dict(result), round(time.time() - t0), "s", flush=True)


def search(g, op, an, seconds):
    """Exact branch and bound (module docstring). True: a set exists; False: none; None: open."""
    ks, sg = g.ops[op]
    legs, t0, stat = [k for k in ks if k in PAIRS], time.time(), Counter()
    contact, n = defaultdict(set), np.array(g.at["n"])
    for c in itertools.product(*[g.m.f[k] for k in ks]):
        x = np.array(g.at["op", op]) + sum(z * np.array(g.at[k, i])
                                           for z, k, i in zip(sg, ks, c, strict=True))
        for y in (x, x + n):
            contact[g.norm(y)].add(tuple(i for k, i in zip(ks, c, strict=True) if k in PAIRS))
    memo, spans, masses = {}, {}, {}

    def flat(b):
        if b not in memo:
            memo[b] = g.flat(b, an)
        return memo[b]

    def span(b):
        if b not in spans:
            spans[b] = Span(g, b)
        return spans[b]

    def possible(b, kept):
        """Is there a flat set inside b with the kept fields and all the masses?"""
        b = flat(b)
        if not b or not set(kept) <= set(b):
            return False
        if b not in masses:
            masses[b] = light(g, span(b)) is not None
        return masses[b]

    def fits(info, k, heavy):
        """Can all the fields `heavy` of kind k be paired inside their classes?"""
        c = Counter(info[k][i][0] for i in heavy)
        bars = {z[0]: z[2] for z in info[k].values()}
        return all(y <= bars[x] for x, y in c.items())

    def avoidable(info, danger):
        """Can pairs make heavy at least one leg of every contact of `danger`?"""
        if len(legs) == 1:
            return fits(info, legs[0], {z[0] for z in danger})
        first = sorted({z[0] for z in danger})
        for n in range(len(first) + 1):
            for heavy in itertools.combinations(first, n):
                if fits(info, legs[0], heavy) and fits(
                        info, legs[1], {z[1] for z in danger if z[0] not in heavy}):
                    return True
        return False

    def missing(a, x, kept):
        c = [k for k in a if k not in kept]
        step = max(1, len(c) // 2)
        while True:
            i = 0
            while i < len(c):
                t = c[:i] + c[i + step:]
                if Span(g, [*kept, *t]).has(x):
                    c = t
                else:
                    i += step
            if step == 1:
                return c
            step //= 2
    stack, seen = [(flat(tuple(range(len(g.fields)))), (), 1.)], set()
    share = 0.
    while stack:
        if time.time() - t0 > seconds:
            print(op, "AN", an, "OPEN after", stat["nodes"], "nodes", dict(stat))
            return None
        a, kept, part = stack.pop()
        share += part                                   # share of the tree closed, for information
        if (a, kept) in seen or not a:
            continue
        seen.add((a, kept))
        stat["nodes"] += 1
        if stat["nodes"] % 1000 == 0:
            print("  ", dict(stat), len(stack), f"{share:.2e}", round(time.time() - t0), flush=True)
        sa, sk = span(a), span(kept)
        info = light(g, sa)
        if info is None:
            stat["pair massless"] += 1
            continue
        forced = [k for k in a if k not in kept
                  and not possible(tuple(x for x in a if x != k), kept)]
        if forced:
            kept = tuple(sorted((*kept, *forced)))
            sk = span(kept)
        free, fixed, danger = [], [], set()
        for x, sets in contact.items():
            on = [z for z in sets if all(info[k][i][1] > info[k][i][2]
                                         for k, i in zip(legs, z, strict=True))]
            if not on or not sa.has(x):
                continue
            if sk.has(x):
                fixed.append(x)
                danger |= set(on)
            else:
                free.append(x)
        dead = danger and not avoidable(info, danger)
        if dead:
            stat["contact unavoidable"] += 1
            continue
        if not free and not fixed:
            print(op, "AN", an, "EXISTS:", [g.fields[k] for k in a], dict(stat))
            return True
        rest = [k for k in a if k not in kept]
        if free:
            cut = min((missing(a, x, kept) for x in free[:12]), key=len)
        elif rest:
            cut = rest[:1]
        else:
            stat["contact at a leaf"] += 1
            continue
        share -= part
        new = []
        for k in cut:
            b = tuple(x for x in a if x != k)
            if possible(b, kept):
                new.append((flat(b), kept))
            kept = tuple(sorted((*kept, k)))
        new.append((a, kept))
        stack += [(*x, part / len(new)) for x in new]
    print(op, "AN", an, "NO SUCH SET (complete):", dict(stat), round(time.time() - t0), "s")
    return False


def main():
    what, *arg = sys.argv[1:]
    g = Labels()
    print("neutral chiral fields", len(g.fields), "| SM-neutral labels: torsion",
          [d for d in g.mod if d], "free rank", g.mod.count(0), flush=True)
    if what == "chars":
        for n in map(int, arg):
            characters(g, n)
    elif what == "check":
        rng = np.random.default_rng(1)
        for _ in range(int(arg[0])):
            a = g.flat(np.flatnonzero(rng.random(len(g.fields)) < rng.uniform(.3, .9)), 0)
            on, sp = [g.fields[k] for k in a], Span(g, a)
            if not a:
                continue
            got = {}
            for op, (ks, sg) in g.ops.items():
                got[op] = any(sp.has(g.norm([
                    t + e * b + sum(z * g.at[k, i][n] for z, k, i in zip(sg, ks, c, strict=True))
                    for n, (t, b) in enumerate(zip(g.at["op", op], g.at["n"], strict=True))]))
                    for c in itertools.product(*[g.m.f[k] for k in ks]) for e in (0, 1))
            assert got == em.proton_some_order(g.m, on), (a, got)
            assert (light(g, sp) is not None) == (mp.masses(g.m, on) == mp.NEED)
            print("agrees with e6_region_masses:", len(a), got, flush=True)
    elif what == "search":
        search(g, arg[0], int(arg[1]), float(arg[2]))


if __name__ == "__main__":
    main()
