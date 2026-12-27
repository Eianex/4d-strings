"""Standard Model readings of a rank-14 table with gauge algebra su(3)^n + su(2)^k + u(1)^m (R6024).

Input: data/e6_orbit_states.json, written by e6_orbit_toral.py: for each orbit and shift, the
left-handed massless states as [Dynkin labels, charges under the u(1)^m, multiplicity].
Colour: one su(3), or the diagonal of several, each with either orientation. Weak su(2): a gauge
su(2), or regular (3 = 2 + 1) or principal (3 = 3) in one or several of the other factors. Y is any
real vector of the Cartan that commutes with both; its value on the used directions is zero.
Filter 1: net (3,2) = 3, net (3,1) = -6, nothing else chiral under su(3) x su(2) (orientation free).
Filter 2 (first moments, linear in Y): sum of Y over (3,2) minus conjugates = 1/2, (3,1) -> -1,
singlets -> 3, doublets -> -3/2, weak spin >= 1 without colour -> 0.
Filter 3 (exact index): search over affine spaces of Y. Count the SM slots with a minus sign. In
every type the entries with equal charge must then add up to zero, so an entry with positive index
has the charge of one with negative index. Branch on the entry with the fewest partners. Each
choice is one linear equation for Y: the depth is at most dim Y and the search is complete.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_orbit_embeddings.py [orbit ...]
"""

import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import sympy as sp

DATA = Path(__file__).resolve().parents[1] / "data/e6_orbit_states.json"


def su3_weights(p, q):
    """Weights (Dynkin labels) of the irrep (p, q), from the difference of tensor products."""
    def sym(n, s):
        out = Counter()
        for a in range(n + 1):
            for b in range(n + 1 - a):
                c = n - a - b
                out[s * (a - b), s * (b - c)] += 1
        return out

    def prod(x, y):
        out = Counter()
        for (a, b), n in x.items():
            for (c, d), k in y.items():
                out[a + c, b + d] += n * k
        return out
    w = prod(sym(p, 1), sym(q, -1))
    if p and q:
        w.subtract(prod(sym(p - 1, 1), sym(q - 1, -1)))
    return {k: n for k, n in w.items() if n}


def decompose(char):
    """{(p, q, s): multiplicity} of a character {(a, b, 2m): n} of su(3) x su(2)."""
    char, out = Counter(char), Counter()
    while char := Counter({k: n for k, n in char.items() if n}):
        a, b, s = max(char, key=lambda k: (k[0] + k[1], k[2], k[0]))
        n = char[a, b, s]
        assert n > 0 and a >= 0 and b >= 0 and s >= 0, (a, b, s, n)
        out[a, b, s] += n
        for (x, y), k in su3_weights(a, b).items():
            for m in range(-s, s + 1, 2):
                char[x, y, m] -= n * k
    return out


def embeddings(ranks):
    """(colour signs, weak types): 0 unused, colour +-1, weak 1 regular (or direct), 2 principal."""
    for col in itertools.product(*[(0, 1, -1) if r == 2 else (0,) for r in ranks]):
        first = next((x for x in col if x), 0)
        if first != 1:
            continue
        for weak in itertools.product(*[(0, 1, 2) if r == 2 else (0, 1) for r in ranks]):
            if any(weak) and not any(c and w for c, w in zip(col, weak, strict=True)):
                yield col, weak


def content(states, ranks, col, weak):
    """{(p, q, s): Counter(charge vector under the commuting Cartan)}."""
    chars = defaultdict(Counter)
    for dyn, u, mult in states:
        a = b = s = 0
        y = []
        at = 0
        for i, r in enumerate(ranks):
            lab, at = dyn[at:at + r], at + r
            if r == 1:
                if weak[i]:
                    s += lab[0]
                else:
                    y.append(lab[0])
                continue
            p, q = lab
            if col[i]:
                a, b = (a + p, b + q) if col[i] > 0 else (a + q, b + p)
            elif weak[i] == 1:
                s += p
                y.append(p + 2 * q)              # the generator diag(1, 1, -2)
            elif weak[i] == 2:
                s += 2 * (p + q)
            else:
                y += [p, q]
        chars[(*y, *u)][a, b, s] += mult
    out = defaultdict(Counter)
    for y, c in chars.items():
        for r, k in decompose(c).items():
            out[r][y] += k
    return out


def nonabelian(cont):
    net = Counter()
    for (p, q, s), c in cont.items():
        if p != q:
            net[(p, q, s) if p > q else (q, p, s)] += sum(c.values()) * (1 if p > q else -1)
    return {r: k for r, k in net.items() if k}


def moments(cont, flip):
    """{oriented representation: vector whose product with Y is the first moment of the index}."""
    out = {}
    for (p, q, s), c in cont.items():
        dim = len(next(iter(c)))
        v = [sum((Fr(x[i]) * k for x, k in c.items()), Fr(0)) for i in range(dim)]
        if flip:
            p, q = q, p
        r = (p, q, s) if p >= q else (q, p, s)
        old = out.get(r, [Fr(0)] * dim)          # conjugates have Y -> -Y: moments add
        out[r] = [x + y for x, y in zip(old, v, strict=True)]
    return out


TARGET = {(1, 0, 1): Fr(1, 2), (1, 0, 0): Fr(-1), (0, 0, 0): Fr(3), (0, 0, 1): Fr(-3, 2)}


def solvable(mom):
    rows, rhs = [], []
    for r, v in mom.items():
        # self-conjugate types: the index is the distribution minus its image, so the moment of the
        # full set equals the moment of the net SM content
        rows.append([sp.Rational(x.numerator, x.denominator) for x in v])
        t = TARGET.get(r, Fr(0))
        rhs.append(sp.Rational(t.numerator, t.denominator))
    a, b = sp.Matrix(rows), sp.Matrix(rhs)
    return a.rank() == a.row_join(b).rank(), a.rank(), a.cols


SLOTS = {(1, 0, 1): {Fr(1, 6): 3}, (0, 1, 0): {Fr(-2, 3): 3, Fr(1, 3): 3},
         (0, 0, 1): {Fr(-1, 2): 3}, (0, 0, 0): {Fr(1): 3}}


def add_equation(system, form, value):
    """Row-reduced system {pivot: (row, rhs)} with form.Y = value added; None if inconsistent."""
    row, rhs = [Fr(x) for x in form], Fr(value)
    for p, (r, b) in system.items():
        if row[p]:
            c = row[p]
            row, rhs = [x - c * y for x, y in zip(row, r, strict=True)], rhs - c * b
    p = next((i for i, x in enumerate(row) if x), None)
    if p is None:
        return system if rhs == 0 else None
    row, rhs = [x / row[p] for x in row], rhs / row[p]
    out = {}
    for k, (r, b) in system.items():
        c = r[p]
        out[k] = ([x - c * y for x, y in zip(r, row, strict=True)], b - c * rhs) if c else (r, b)
    out[p] = (row, rhs)
    return out


def exact_types(cont, flip):
    """[(slots, {form: signed multiplicity}, self-conjugate?)] with one orientation per type."""
    types = defaultdict(Counter)
    for (p, q, s), c in cont.items():
        if flip:
            p, q = q, p
        if p == q:
            good = (p, q, s)
        elif p + q == 1:
            good = (1, 0, 1) if s == 1 else (0, 1, 0) if s == 0 else (1, 0, s)
        else:
            good = (max(p, q), min(p, q), s)
        for y, k in c.items():
            if (p, q, s) == good:
                types[good][y] += k
            else:
                types[good][tuple(-x for x in y)] -= k
    order = [(1, 0, 1), (0, 1, 0)]
    return [(SLOTS.get(r, {}), types[r], r[0] == r[1])
            for r in sorted(types, key=lambda r: (order.index(r) if r in order else 2,
                                                  sum(map(abs, types[r].values())), r))]


def residual(types, system):
    """Net index of every type on the affine space ``system``: {(row, constant): n}, minus the SM
    slots; None if a type without free forms is wrong."""
    out = []
    for slots, forms, real in types:
        net = Counter()
        for y, n in forms.items():
            row, c = list(y), Fr(0)
            for p, (r, b) in system.items():
                if row[p]:
                    k = row[p]
                    row, c = [x - k * z for x, z in zip(row, r, strict=True)], c + k * b
            net[tuple(row), c] += n
            if real:
                net[tuple(-x for x in row), -c] -= n
        zero = (Fr(0),) * len(next(iter(forms)))
        for v, n in slots.items():
            net[zero, v] -= n
            if real:
                net[zero, -v] += n
        net = {x: n for x, n in net.items() if n}
        if net and not any(any(x[0]) for x in net):
            return None
        out.append(net)
    return out


def exact(cont, flip, limit=3000, every=None):
    """(affine space of hypercharges with the SM index, None or "limit"; spaces visited).
    With a dict ``every`` the search does not stop, and all the solution spaces go there."""
    types, seen = exact_types(cont, flip), set()

    def go(system):
        key = tuple(sorted((p, tuple(r), b) for p, (r, b) in system.items()))
        if key in seen:
            return None
        seen.add(key)
        if len(seen) > limit:
            raise OverflowError
        res = residual(types, system)
        if res is None:
            return None
        if not any(res):
            if every is None:
                return system
            every[key] = system
            return None
        best = None
        for net in res:
            for (row, c), n in net.items():
                eqs = set()
                for (r, b), k in net.items():
                    if n * k < 0:                # equal charges must add up to zero
                        f = [x - y for x, y in zip(row, r, strict=True)]
                        p = next((x for x in f if x), None)
                        if p is not None:
                            eqs.add((tuple(x / p for x in f), (b - c) / p))
                if best is None or len(eqs) < len(best):
                    best = eqs
            if not best and best is not None:
                return None
        for f, b in sorted(best):
            new = add_equation(system, f, b)
            if new is not None and len(new) > len(system):
                got = go(new)
                if got is not None:
                    return got
        return None

    start = {}
    for r, v in moments(cont, flip).items():     # necessary linear conditions first
        start = add_equation(start, v, TARGET.get(r, Fr(0)))
    try:
        return go(start), len(seen)
    except OverflowError:
        return "limit", len(seen)


def analyse(name, table):
    ranks = table["ranks"]
    states = [(d, [Fr(x) for x in u], k) for d, u, k in table["states"]]
    total, good, ok = 0, Counter(), []
    for col, weak in embeddings(ranks):
        total += 1
        cont = content(states, ranks, col, weak)
        net = nonabelian(cont)
        if net not in ({(1, 0, 1): 3, (1, 0, 0): -6}, {(1, 0, 1): -3, (1, 0, 0): 6}):
            continue
        flip = net[1, 0, 1] < 0
        good[sum(map(bool, col)), sum(map(bool, weak))] += 1
        s = solvable(moments(cont, flip))
        if s[0]:
            ok.append((col, weak, *exact(cont, flip)))
    sol = [x for x in ok if isinstance(x[2], dict)]
    open_ = sum(x[2] == "limit" for x in ok)
    print(f"{name}: {total} embeddings, {sum(good.values())} pass the nonabelian index "
          f"(colour, weak factors): {dict(good)}")
    print(f"    first-moment hypercharge: {len(ok)}, exact three-family index: {len(sol)}, "
          f"undecided {open_}, spaces visited {sum(x[3] for x in ok)}", flush=True)
    for col, weak, system, _ in sol:
        print("     colour", col, "weak", weak, "Y fixed on", len(system), "directions", flush=True)
    return total, sum(good.values()), len(ok), len(sol), open_


def main():
    for name, table in json.loads(DATA.read_text()).items():
        if len(sys.argv) < 2 or name.split()[1].strip(",") in sys.argv[1:]:
            analyse(name, table)


if __name__ == "__main__":
    main()
