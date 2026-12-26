# ruff: noqa: E501
r"""The picture rule with ALL assignments of pictures (task coefficient-rule, section 3). e16b_couplings_zeros.Closure stops after 40 assignments without twist fields.

control FIELDS.pkl VALUES.json KEY     no value away from zero may be killed by an assignment without pieces
scan OUT.json                          adds "zero with all pictures" to every row of a file of coefficient_rule_scan.py (FIELDS.pkl, IDS needed): python FILE scan ROWS.json FIELDS.pkl [EXPORT.json.gz]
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


def canonical(a, b):
    """(form of the pair of matrices that does not depend on the names of the points, sign), sign 0 if a relabelling maps the piece to minus itself."""
    N = len(a)
    code = a * 1000 + b
    col = [0] * N
    for _ in range(N):
        new = [(col[i], tuple(sorted((int(code[i, j]), col[j]) for j in range(N) if j != i))) for i in range(N)]
        rank = {c: k for k, c in enumerate(sorted(set(new)))}
        new = [rank[c] for c in new]
        if new == col:
            break
        col = new
    cls = [[i for i in range(N) if col[i] == c] for c in sorted(set(col))]
    d = (a - b) // 6
    best, sg = None, 0
    iu = np.triu_indices(N, 1)
    for q in itertools.product(*(itertools.permutations(c) for c in cls)):
        o = np.array([i for c in q for i in c])
        k = code[np.ix_(o, o)][iu].tobytes()
        if best is not None and k > best:
            continue
        s = -1 if sum(d[o[i], o[j]] for i, j in zip(*iu, strict=True) if o[i] > o[j]) % 2 else 1
        if best is None or k < best:
            best, sg = k, s
        elif s != sg:
            sg = 0
    return best, sg


def cancels(amp, ids):
    """An assignment of pictures (a, b at -1/2, c at -1) in which the finite sum of pieces is empty after renaming the n + 3 points, or None. No prime, no integral."""
    import coefficient_rule_zero as cz

    tw, ev = [i for i in ids if amp.al.tw[i]], [i for i in ids if not amp.al.tw[i]]
    if tw:
        orders = [(*t, c, *less(ev, c)) for c in sorted(set(ev)) for t in (tw, tw[::-1])]
    else:
        orders = [(a, b, *less(less(less(ids, a), b), c), c) for a, b in sorted(set(itertools.permutations(ids, 2))) for c in sorted(set(less(less(ids, a), b)))]
    for o in orders:
        f, n = cz.forms(amp, o)
        if any(len(k) == 3 or k[1] == cz.O for _, x, y in f for k in (*x, *y)):
            continue                                             # stays on the double cover
        tot = Counter()
        for w, x, y in f:
            a, b, s = full(x, y, n)
            k, t = canonical(a, b)
            tot[k] += complex(w).real * s * t
        if all(abs(v) < 1e-9 for v in tot.values()):
            return o
    return None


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
        q, v, e = (r["fields"], r.get("mu"), r.get("error") or 0) if isinstance(r, dict) else (r[0], r[1], 0)
        if v is None or osc & set(q) or sum(amp.al.tw[at[i]] for i in q) > 2:
            continue
        ids = [at[i] for i in q]
        z, zero = new.zero(ids) or cancels(amp, ids) is not None, abs(v) < max(4 * e, 1e-6)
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
        if r["verdict"].startswith("zero") and not z:
            r["pieces cancel in a picture"] = c = all(cancels(amp, q) is not None for q in qs)
            z = "pieces cancel" if c else z
        stat[r["degree"], r["twist"], "40 pictures: zero" if o else ("a picture whose pieces cancel" if z == "pieces cancel" else "all pictures: zero" if z else "pictures: not seen"), r["verdict"]] += 1
    d["counts (degree, twist fields, picture rule, constant-term rule)"] = [[*k, v] for k, v in sorted(stat.items())]
    json.dump(d, open(path, "w"), separators=(",", ":"))
    for k, v in sorted(stat.items()):
        print(*k, v, flush=True)


if __name__ == "__main__":
    {"control": control, "scan": scan}[sys.argv[1]](*sys.argv[2:])
