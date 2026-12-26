# ruff: noqa: E501
"""All embeddings of SU(3) x SU(2) x U(1)_Y in the SU(3)^7 model with N complete net families and nothing
else chiral (task su3-7-breaking).

Factors 0..2 = Y1..Y3 (level 1), 3..5 = X1..X3 (level 2); Z is left out (only an adjoint is charged under it,
it is real and no massless field can lock Z to another factor).  Every factor is one of
  C / c   colour, fundamental = 3 / 3bar        W  weak doublet + singlet (Y = t, t, -2t)
  T       weak triplet (real SU(2) in SU(3))     N  neutral (Y = p, q, -p-q)
Y is real, not on a grid: the condition "net content = N families" is solved by cases.  A linear form that
does not cancel must meet one of opposite sign in its class; each choice is one linear equation.
Run: python FILE   (writes data/su3_7_embeddings.json)
"""

import itertools
import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

DATA = Path(__file__).parent.parent / "data"
F3, B3, A8 = (1, 0), (0, 1), (1, 1)
NAMES = ["Y1", "Y2", "Y3", "X1", "X2", "X3"]


def fields():
    """(name, sector, {factor: rep}, copies) in the orientation where A and B are (3, 3, 3)."""
    out = [("A", "U", {0: F3, 1: F3, 2: F3}, 1), ("B", "U", {3: F3, 4: F3, 5: F3}, 3), ("C", "T3", {3: B3, 4: B3, 5: B3}, 1)]
    for i in range(3):
        j, k = [x for x in range(3) if x != i]
        out += [(f"D{i + 1}", "T2", {i: B3, 3 + j: B3, 3 + k: B3}, 1), (f"E{i + 1}", "T2", {i: B3, 3 + i: F3}, 1),
                (f"F{i + 1}", "T1", {i: F3, 3 + i: B3}, 1), (f"P{i + 1}", "T3", {3 + i: A8}, 1)]
    return out


def check_fields():
    """The list above is the derived spectrum (data/su3_7_spectrum.json) with Y1 and X1 conjugated."""
    d = json.loads((DATA / "su3_7_spectrum.json").read_text())
    got, want = Counter(), Counter()
    for _, r, n in d["fields"]:
        r = [tuple(r[2 * i : 2 * i + 2]) for i in range(7)]
        r[0], r[3] = r[0][::-1], r[3][::-1]
        got[tuple(r)] += n
    for _, _, f, n in fields():
        want[tuple(f.get(i, (0, 0)) for i in range(7))] += n
    want[((0, 0),) * 6 + (A8,)] += 1
    assert got == want
    return True


W3 = [(1, 0), (-1, 1), (0, -1)]  # weights of the fundamental


def variables(emb):
    """Index of the Y variables: {factor: list of three linear forms (tuples; last entry = constant)}."""
    n = sum({"W": 1, "N": 2}.get(e, 0) for e in emb)
    val, at = {}, 0

    def unit(cs):
        v = [Fr(0)] * (n + 1)
        for i, c in cs:
            v[i] += c
        return tuple(v)

    for i, e in enumerate(emb):
        if e == "W":
            val[i] = [unit([(at, 1)]), unit([(at, 1)]), unit([(at, -2)])]
            at += 1
        elif e == "N":
            val[i] = [unit([(at, 1)]), unit([(at + 1, 1)]), unit([(at, -1), (at + 1, -1)])]
            at += 2
        else:
            val[i] = [unit([])] * 3
    return n, val


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def neg(a):
    return tuple(-x for x in a)


def states(rep, e, vals):
    """[(colour weight, 2 T3, form)] of one factor."""
    fund = [((W3[i] if e == "C" else (-W3[i][0], -W3[i][1]) if e == "c" else (0, 0)),
             {"W": (1, -1, 0), "T": (2, 0, -2)}.get(e, (0, 0, 0))[i], vals[i]) for i in range(3)]
    anti = [((-c[0], -c[1]), -m, neg(y)) for c, m, y in fund]
    if rep == F3:
        return fund
    if rep == B3:
        return anti
    out = [((a[0][0] + b[0][0], a[0][1] + b[0][1]), a[1] + b[1], add(a[2], b[2])) for a in fund for b in anti]
    out.remove(((0, 0), 0, tuple([Fr(0)] * len(vals[0]))))
    return out


def irreps(st):
    """Counter of states -> Counter {(colour rep, SU(2) dimension, form): number} (alternating sums)."""
    rho = [((0, 0), 1), ((2, -1), -1), ((-1, 2), -1), ((3, 0), 1), ((0, 3), 1), ((2, 2), -1)]
    out = Counter()
    for (c, m, y) in list(st):
        if min(c) < 0 or m < 0:
            continue
        n = sum(s * (st.get(((c[0] + r[0], c[1] + r[1]), m, y), 0) - st.get(((c[0] + r[0], c[1] + r[1]), m + 2, y), 0)) for r, s in rho)
        if n:
            out[c, m + 1, y] = n
    return out


def content(emb, fl=None):
    """{field name: irreps} for one embedding."""
    n, val = variables(emb)
    out = {}
    for name, _, f, mult in fl or fields():
        st = Counter({((0, 0), 0, tuple([Fr(0)] * (n + 1))): mult})
        for i, rep in f.items():
            new = Counter()
            for (c, m, y), k in st.items():
                for c2, m2, y2 in states(rep, emb[i], val[i]):
                    new[(c[0] + c2[0], c[1] + c2[1]), m + m2, add(y, y2)] += k
            st = new
        out[name] = irreps(st)
    return n, out


def net_classes(n, cont):
    """{(colour rep with a >= b, dim): Counter form -> signed number}; complex reps oriented to a > b."""
    out = {}
    for irr in cont.values():
        for (c, d, y), k in irr.items():
            if c[0] < c[1]:
                c, y, k = c[::-1], neg(y), -k
            cl = out.setdefault((c, d), Counter())
            if c[0] == c[1]:  # real: orient the form
                lead = next((x for x in y if x), 0)
                if not lead:
                    continue
                if lead < 0:
                    y, k = neg(y), -k
            cl[y] += k
    return {c: Counter({y: k for y, k in cl.items() if k}) for c, cl in out.items()}


def target(n, fam, sign):
    """The families, colour orientation sign (+1: Q is a 3)."""
    z = [Fr(0)] * n
    t = {}

    def put(c, d, y, k):
        t.setdefault((c, d), Counter())[tuple(z + [y])] += k

    put(F3, 2, Fr(1, 6) * sign, fam * sign)
    put(F3, 1, Fr(2, 3) * sign, -fam * sign)
    put(F3, 1, -Fr(1, 3) * sign, -fam * sign)
    put((0, 0), 2, Fr(1, 2), -fam)
    put((0, 0), 1, Fr(1), fam)
    return t


def substitute(cls, i, eq):
    """Replace variable i by the form eq (which does not contain it)."""
    out = {}
    for c, cl in cls.items():
        new = Counter()
        for y, k in cl.items():
            if y[i]:
                f = y[i]
                y = tuple((Fr(0) if j == i else x) + f * e for j, (x, e) in enumerate(zip(y, eq, strict=True)))
            if c[0][0] == c[0][1]:
                lead = next((x for x in y if x), 0)
                if not lead:
                    continue
                if lead < 0:
                    y, k = neg(y), -k
            new[y] += k
        new = Counter({y: k for y, k in new.items() if k})
        if new:
            out[c] = new
    return out


def solve(n, cls, limit=200000):
    """All maximal linear families of Y with every class empty: list of {variable: form}."""
    found, seen, count = set(), set(), 0

    def apply(sol, i, eq):
        out = {}
        for j, f in sol.items():
            k = f[i]
            out[j] = tuple((Fr(0) if m == i else x) + k * e for m, (x, e) in enumerate(zip(f, eq, strict=True))) if k else f
        out[i] = eq
        return out

    stack = [(cls, {})]
    while stack:
        cl, sol = stack.pop()
        count += 1
        if count > limit:
            return found, False
        if not cl:
            found.add(tuple(sorted(sol.items())))
            continue
        # smallest number of branches
        best = None
        for c, x in cl.items():
            real = c[0][0] == c[0][1]
            for y, k in x.items():
                opts = [add(y, neg(z)) for z, q in x.items() if z != y and (q > 0) != (k > 0)]
                if real:
                    opts += [add(y, z) for z, q in x.items() if z != y and (q > 0) == (k > 0)] + [y]
                opts = [o for o in opts if any(o[:-1])]
                if best is None or len(opts) < len(best):
                    best = opts
                if not best:
                    break
            if best is not None and not best:
                break
        for o in {normal(o) for o in best}:
            i = next(j for j, x in enumerate(o) if x)
            eq = tuple(Fr(0) if j == i else -x for j, x in enumerate(o))
            s2 = apply(sol, i, eq)
            key = tuple(sorted(s2.items()))
            if key in seen:
                continue
            seen.add(key)
            stack.append((substitute(cl, i, eq), s2))
    return found, True


def normal(o):
    lead = next(x for x in o if x)
    return tuple(x / lead for x in o)


def values(emb, sol, n, free=None):
    """Y on the fundamental of every factor; free variables get the given numbers (default 0)."""
    x = [None] * n
    free = free or [Fr(0)] * n
    s = dict(sol)
    base = [Fr(0) if i in s else free[i] for i in range(n)]
    for i in range(n):
        x[i] = base[i] if i not in s else sum((a * b for a, b in zip(s[i], base + [Fr(1)], strict=True)), Fr(0))
    _, val = variables(emb)
    return [tuple(sum((a * b for a, b in zip(f, x + [Fr(1)], strict=True)), Fr(0)) for f in val[i]) for i in range(6)]


LEVEL = [1, 1, 1, 2, 2, 2]


def levels(emb, ys):
    k3 = sum(LEVEL[i] for i, e in enumerate(emb) if e in "Cc")
    k2 = sum(LEVEL[i] * {"W": 1, "T": 4}.get(e, 0) for i, e in enumerate(emb))
    return k3, k2, 2 * sum(LEVEL[i] * sum(v * v for v in y) for i, y in enumerate(ys))


def canonical(emb, ys):
    """Representative under the common permutations of (Y_i, X_i), the Weyl groups and colour conjugation."""
    best = None
    flip = {"C": "c", "c": "C"}
    for p in itertools.permutations(range(3)):
        q = [p[i] for i in range(3)] + [3 + p[i] for i in range(3)]
        for fl in (False, True):
            e = tuple(flip.get(emb[i], emb[i]) if fl else emb[i] for i in q)
            y = tuple(tuple(ys[i]) if emb[i] == "W" else tuple(sorted(ys[i], reverse=True)) for i in q)
            if best is None or (e, y) < best:
                best = (e, y)
    return best


def main():
    print("spectrum equals the derived one:", check_fields())
    t0, stat, sols, cut = time.time(), Counter(), {}, []
    seen = set()
    for emb in itertools.product("CcWTN", repeat=6):
        if not set(emb) & {"C", "c"} or not set(emb) & {"W", "T"}:
            continue
        can = canonical(emb, [(Fr(0),) * 3] * 6)[0]
        if can in seen:
            continue
        seen.add(can)
        emb = can
        stat["embeddings"] += 1
        n, cont = content(emb)
        cls = net_classes(n, cont)
        # Y-blind counts
        cnt = {c: sum(x.values()) for c, x in cls.items() if c[0][0] != c[0][1]}
        q = cnt.get((F3, 2), 0)
        if any(v for c, v in cnt.items() if c not in ((F3, 2), (F3, 1))) or cnt.get((F3, 1), 0) != -2 * q:
            stat["coloured exotics net without Y"] += 1
            continue
        if q == 0:
            stat["no net quark doublets"] += 1
            continue
        stat[f"candidate with {abs(q)} net quark doublets"] += 1
        t = target(n, abs(q), 1 if q > 0 else -1)
        for c, x in t.items():
            cl = cls.setdefault(c, Counter())
            for y, k in x.items():
                cl[y] -= k
        cls = {c: Counter({y: k for y, k in x.items() if k}) for c, x in cls.items()}
        cls = {c: x for c, x in cls.items() if x}
        found, done = solve(n, cls)
        if not done:
            cut.append("".join(emb))
        print("".join(emb), "N", abs(q), "solutions", len(found), "complete" if done else "CUT", f"[{time.time() - t0:.0f} s]", flush=True)
        for sol in found:
            free = n - len(sol)
            ys = values(emb, sol, n)
            key = canonical(emb, ys)
            sols[key, free] = (abs(q), sol)
    print(dict(stat), "cut:", cut)
    rows = []
    for (key, free), (q, sol) in sorted(sols.items(), key=lambda kv: (kv[0][1], levels(*kv[0][0]), kv[0])):
        emb, ys = key
        k = levels(emb, ys)
        rows.append({"embedding": "".join(emb), "Y": [[str(v) for v in y] for y in ys], "families": q, "free parameters": free, "levels": [str(x) for x in k], "kY/k2": str(k[2] / k[1])})
    (DATA / "su3_7_embeddings.json").write_text(json.dumps({"factors": NAMES, "statistics": dict(stat), "cut": cut, "solutions": rows}, indent=0))
    print(len(rows), "solutions", Counter((r["families"], r["free parameters"]) for r in rows))


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    main()
