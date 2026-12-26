# ruff: noqa: E501
r"""The picture rule with ALL assignments of pictures, and the symmetry rule (task coefficient-rule, section 3).

e16b_couplings_zeros.Closure stops after 40 assignments without twist fields; here all are tried. Symmetry rule: in SOME assignment the sum of pieces vanishes after averaging over
the permutations of the k points that keep the exponents modulo 1. Both are exact: the amplitude does not depend on the assignment nor on the names of the points.

control FIELDS.pkl VALUES.json KEY     no value away from zero may be killed by an assignment without pieces
scan OUT.json                          adds both rules to every row of a file of coefficient_rule_scan.py: python FILE scan ROWS.json FIELDS.pkl [EXPORT.json.gz]
"""

import itertools
import json
import sys
from collections import Counter

import e16b_couplings_zeros as ez
import numpy as np


class All(ez.Closure):
    most = 10**9


def full(left, right, n):
    """Exponents of all pairs of the n + 3 points (0 at z = 1, n + 1 at z = 0, n + 2 at infinity) with every row sum -2 (the ghost factor of the three fixed points is included),
    as two symmetric matrices in units of 1/6, and the sign between the stored integrand and prod_(i<j) (z_i - z_j)^E."""
    out = []
    for e in (left, right):
        m = np.zeros((n + 3, n + 3))
        for (i, j), v in e.items():
            if (i, j) != (0, n + 1):
                m[i, j] = m[j, i] = float(v)
        s = -2 - m.sum(1)
        m[n + 2, 1 : n + 1] = m[1 : n + 1, n + 2] = s[1 : n + 1]
        # rows 0, n + 1, n + 2: u + x = s0, u + y = s1, x + y = s2
        s0, s1, s2 = s[0], s[n + 1], -2 - m[n + 2, 1 : n + 1].sum()
        u, x, y = (s0 + s1 - s2) / 2, (s0 + s2 - s1) / 2, (s1 + s2 - s0) / 2
        for (i, j), v in (((0, n + 1), u), ((0, n + 2), x), ((n + 1, n + 2), y)):
            m[i, j] = m[j, i] = v
        k = np.round(6 * m).astype(int)
        assert np.abs(6 * m - k).max() < 1e-6
        out.append(k)
    d = (out[0] - out[1])[: n + 2, n + 2].sum()
    assert d % 6 == 0
    return out[0], out[1], -1 if d // 6 % 2 else 1


PRIME = 2**61 - 1


def group(c, most=50000, to=None):
    """Permutations g of the points with c[g i, g j] = to[i, j] (default: c itself), by backtracking."""
    N, out, to = len(c), [], c if to is None else to

    def go(g):
        k = len(g)
        if len(out) > most:
            return
        if k == N:
            out.append(tuple(g))
            return
        for x in range(N):
            if x not in g and all(c[x, g[i]] == to[k, i] for i in range(k)):
                go([*g, x])

    go([])
    return out


def average(pieces, seed=1, most=50000):
    """Is sum_t w_t sum_g l_t(g z) r_t(g z') identically zero? The integrand is |C|^2 l conj(r), C = prod z_ij^c with c in (-1, 0] fixed by the exponents modulo 1, g runs over
    the permutations of the points that keep c. Tested at random points modulo 2^61 - 1 (an identity between rational functions). Contains the renaming of points and every linear
    relation between the pieces. pieces: [(weight, left, right)] in the notation of `full`, with n. Returns (True or False, order of the group)."""
    rng = np.random.default_rng(seed)
    ms = [(w, *full(x, y, pieces[1])) for w, x, y in pieces[0]]
    c = base(ms[0][1])
    same, rest = [], []
    for w, a, b, sg in ms:
        d = base(a)
        assert (d == base(b)).all()
        if (d != c).any():                                       # other exponents modulo 1: rename the points if that gives c
            g = next(iter(group(d, 0, c)), None)
            if g is None:
                rest.append((w, a, b, sg))
                continue
            odd = sum(int(a[g[i], g[j]] - b[g[i], g[j]]) // 6 for i in range(len(c)) for j in range(i + 1, len(c)) if g[i] > g[j])
            a, b, sg = a[np.ix_(g, g)], b[np.ix_(g, g)], sg * (-1) ** (odd % 2)
        same.append((w, a, b, sg))
    ok, order = _average(same, c, rng, most)
    if ok and rest:
        return _average_rest(rest, rng, most)
    return ok, order


def base(a):
    c = -((-a) % 6)
    np.fill_diagonal(c, 0)
    return c


def _average_rest(ms, rng, most):
    out = [_average([m for m in ms if (base(m[1]) == c).all()], c, rng, most) for c in {base(m[1]).tobytes(): base(m[1]) for m in ms}.values()]
    return all(x for x, _ in out), max(k for _, k in out)


def _average(ms, c, rng, most):
    G = group(c, most)
    if len(G) > most:
        return None, len(G)
    N = len(c)
    pt = [[int(x) for x in rng.integers(1, PRIME, N)] for _ in range(2)]
    pw = []
    for z in pt:
        t = {}
        for i in range(N):
            for j in range(N):
                if i != j:
                    d = (z[i] - z[j]) % PRIME
                    inv = pow(d, -1, PRIME)
                    t[i, j] = {0: 1} | {m: pow(d, m, PRIME) for m in range(1, 7)} | {-m: pow(inv, m, PRIME) for m in range(1, 7)}
        pw.append(t)
    from fractions import Fraction as Fr

    w0 = ms[0][0]
    tab = []
    for w, a, b, s in ms:
        r = Fr(float((w / w0).real)).limit_denominator(4096)
        assert abs(complex(w / w0) - float(r)) < 1e-9
        left = [(i, j, int(a[i, j] - c[i, j]) // 6) for i in range(N) for j in range(i + 1, N) if a[i, j] != c[i, j]]
        q = [(i, j, int(b[i, j] - c[i, j]) // 6) for i in range(N) for j in range(i + 1, N) if b[i, j] != c[i, j]]
        tab.append((s * r.numerator * pow(r.denominator, -1, PRIME) % PRIME, left, q))
    tot = 0
    for g in G:
        for w, left, q in tab:
            x = w
            for i, j, m in left:
                x = x * pw[0][g[i], g[j]][m] % PRIME
            for i, j, m in q:
                x = x * pw[1][g[i], g[j]][m] % PRIME
            tot += x
    return tot % PRIME == 0, len(G)


def symmetric(amp, ids):
    """An assignment of pictures whose sum of pieces vanishes after averaging over the symmetries of the integral: (assignment, order of the group), or None."""
    import coefficient_rule_zero as cz

    for o in assignments(amp, ids):
        f, n = cz.forms(amp, o)
        if any(len(k) == 3 or k[1] == cz.ORIGIN for _, x, y in f for k in (*x, *y)):
            continue
        if not f:
            return o, 0
        z, k = average((f, n))
        if z:
            return o, k
    return None


def assignments(amp, ids):
    tw, ev = [i for i in ids if amp.al.tw[i]], [i for i in ids if not amp.al.tw[i]]
    if tw:
        return [(*t, c, *less(ev, c)) for c in sorted(set(ev)) for t in (tw, tw[::-1])]
    return [(a, b, *less(less(less(ids, a), b), c), c) for a, b in sorted(set(itertools.permutations(ids, 2))) for c in sorted(set(less(less(ids, a), b)))]


def less(q, x):
    q = list(q)
    q.remove(x)
    return q


def control(fields, values, key):
    import b565_descent_zeros as bz

    try:
        amp, at, osc = bz.amplitude(fields)
    except KeyError:
        import higher_couplings_amplitude as h

        amp, osc = h.Amplitude(fields), set()
        at = {i: i for i in range(len(amp.al.tw))}
    new, old, stat, bad = All(amp), ez.Closure(amp), Counter(), []
    for r in json.load(open(values))[key]:
        q, v, e = (r["fields"], r.get("mu"), r.get("error") or 0) if isinstance(r, dict) else (r[0], r[1], r[2] if key.startswith("two") else 0)
        if v is None or osc & set(q) or sum(amp.al.tw[at[i]] for i in q) > 2:
            continue
        ids = [at[i] for i in q]
        z, zero = new.zero(ids) or symmetric(amp, ids) is not None, abs(v) < max(4 * e, 1e-6)
        stat["value zero" if zero else "value not zero", "all pictures: zero" if z else "all pictures: not seen", "40 pictures: zero" if old.zero(ids) else "40 pictures: not seen"] += 1
        if z and not zero:
            bad.append((q, v, e))
    print(fields.split("/")[-1], *(f"{k}: {v}" for k, v in sorted(stat.items())), f"FALSE ZEROS {len(bad)} {bad[:3]}", sep="\n  ", flush=True)


def scan(path, fields, export=None):
    d = json.load(open(path))
    if export:
        import higher_couplings_amplitude as h
        from coefficient_rule_scan import labels

        amp, ids = h.Amplitude(fields), labels(json.load(__import__("gzip").open(export)), fields)
        items = [list(itertools.product(*[ids[x] for x in r["names"]])) for r in d["rows"]]
    else:
        import b565_descent_zeros as bz

        amp, at, _ = bz.amplitude(fields)
        items = [[tuple(at[i] for i in r["fields"])] for r in d["rows"]]
    new, old, stat = All(amp), ez.Closure(amp), Counter()
    for r, qs in zip(d["rows"], items, strict=True):
        qs = {tuple(sorted(q)) for q in qs}
        r["zero with all pictures"] = z = all(bool(new.zero(q)) for q in qs)
        r["zero with 40 pictures"] = o = all(bool(old.zero(q)) for q in qs)
        if not z and r["verdict"] != "four twist fields":
            got = [symmetric(amp, q) for q in qs]
            if all(x is not None for x in got):
                r["zero by symmetry, order of the group"] = max(x[1] for x in got)
                z = "symmetry"
        stat[r["degree"], r["twist"], "40 pictures: zero" if o else ("a picture that vanishes by symmetry" if z == "symmetry" else "all pictures: zero" if z else "pictures: not seen"), r["verdict"]] += 1
    d["counts (degree, twist fields, picture rule, constant-term rule)"] = [[*k, v] for k, v in sorted(stat.items())]
    json.dump(d, open(path, "w"), separators=(",", ":"))
    for k, v in sorted(stat.items()):
        print(*k, v, flush=True)


if __name__ == "__main__":
    {"control": control, "scan": scan}[sys.argv[1]](*sys.argv[2:])
