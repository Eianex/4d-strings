# ruff: noqa: E501, E741, E731
"""Which order-3 R characters of T3 leave how many massless half-charged pairs, all of them (task t3-vacuum).

W has order 3 modulo the picture-changing roots, so a protection contains a character chi of order 3^k with chi(W) != 1.  Here all order-3 ones on the
neutral fields (3^16 for T3), extended to the charged fields (the extension is unique up to a hypercharge phase, which changes no pairing).  In every
class of a kind the excess of fields over conjugates stays massless.  Kernel: t3_vacuum_exotics.c (gcc -O3 -march=native).
Run: python FILE TABLE BINARY MIN_FIELDS MAX_HALF_PAIRS MAX_NF OUT.txt
"""

import subprocess
import sys
import tempfile
from fractions import Fraction as Fr

from t2_vacuum import Model, hnf
from t2_vacuum_scan import coords, dot, null3


def rank3(rows):
    piv = []
    for r in rows:
        r = [x % 3 for x in r]
        for k, q in piv:
            r = [(x - r[k] * y) % 3 for x, y in zip(r, q, strict=True)]
        k = next((i for i, x in enumerate(r) if x), None)
        if k is not None:
            piv.append((k, [x * r[k] % 3 for x in r]))
    return len(piv)


def columns(m):
    """(kinds, sizes, matrix): one row per free digit plus the offset, one column per field, W - conjugate or broken root."""
    six = lambda w: [int(6 * Fr(x)) for x in w] + [0] * 10
    sm = [six(w) for w in m.d["colour and weak"]]
    h = hnf([*m.v, *m.R, m.W, *sm])
    c = lambda v: coords(h, v)
    base = [c(r) for r in [*m.R, *sm]]
    z = null3([*base, c(m.W)], len(h))
    b = next(x for x in null3(base, len(h)) if dot(x, c(m.W)))
    b = b if dot(b, c(m.W)) == 1 else [2 * x % 3 for x in b]
    f = [c(m.v[i]) for i in m.ne]
    sel = []
    for x in z:
        if rank3([[dot(s, y) for y in f] for s in [*sel, x]]) > len(sel):
            sel.append(x)
    blocks = [f, [y for r, x in zip(m.gauge, m.glab, strict=True) if not any(x) and (y := c(r)) is not None]]
    sub, names = lambda a, *b: [x - sum(y) for x, *y in zip(a, *b, strict=True)], []
    for x in sorted({x for x in m.lab if any(x) and min(x[:3]) >= 0}):
        neg, cj = tuple(-a for a in x), (x[1], x[0], x[2], -x[3])
        if cj in names:
            continue
        names.append(x)
        minus = [-a for a in sm[2]]
        part = [c(sub(m.W, m.v[i], minus)) for i in m.by[x]] if cj == x and x[2] else [c(sub(m.W, m.v[j])) for j in m.by.get(neg, [])]
        blocks += [[c(m.v[i]) for i in m.by[x]], part, [c(r) for r, l in zip(m.gauge, m.glab, strict=True) if l == x], [c(sub(m.W, r)) for r, l in zip(m.gauge, m.glab, strict=True) if l == neg]]
    cols = [y for k in blocks for y in k]
    return names, [len(k) for k in blocks], [[dot(s, y) for y in cols] for s in [*sel, b]]


if __name__ == "__main__":
    names, size, mat = columns(Model(sys.argv[1]))
    print("kinds", [" ".join(map(str, x)) for x in names], "digits", len(mat) - 1)
    with tempfile.NamedTemporaryFile("w", suffix=".txt") as t, open(sys.argv[6], "w") as out:
        t.write(f"{len(mat) - 1} {len(mat[0])} {len(size)}\n" + " ".join(map(str, size)) + "\n" + "\n".join(" ".join(map(str, r)) for r in mat) + "\n")
        t.flush()
        r = subprocess.run([sys.argv[2], t.name, *sys.argv[3:6]], stdout=out, stderr=subprocess.PIPE, text=True, check=True)
    print("characters by number of massless half-charged kinds of pairs:", r.stderr)
