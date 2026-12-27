# ruff: noqa: E501, E741, E731
"""All gauge characters of order 2 and 3 of T3 on the three chiral families, without the signatures of Torus.kernels (task t3-proton).

Index argument in t3_proton_index.py.  Order 2: 2^16 characters here; order 3: 3^16 in t3_proton_index.c.  Character = values on the lattice of all fields, trivial on W, the picture changes and the colour
and weak roots (that fixes it on charged fields up to a phase of hypercharge, which changes no index condition and no operator).
Survivors that forbid something: up to the sign and the Weyl group of the hidden algebra, is D = 0 possible on the torus with full rank (Torus.alive)?
Run: gcc -O3 -march=native -o BINARY t3_proton_index.c;  python FILE BINARY SCRATCH OUT.json
"""

import itertools
import json
import subprocess
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model, hnf
from t2_vacuum_scan import coords
from t3_vacuum_two import Torus, dot, nullp

X = lambda *x: tuple(Fr(a) for a in x)
KINDS = {"Q": X(1, 0, 1, "1/6"), "u": X(0, 1, 0, "-2/3"), "d": X(0, 1, 0, "1/3"), "L": X(0, 0, 1, "-1/2"), "e": X(0, 0, 0, 1), "f": X(0, 0, 0, "1/2"), "t": X(1, 0, 0, "1/6")}
OPS = ("udd", "QdL", "LLe", "QQQL", "uude")


def matrix(m, p):
    """(rows = independent characters mod p, block sizes): neutral fields, then X and minus the conjugates for each kind."""
    six = lambda w: [int(6 * Fr(x)) for x in w] + [0] * 10
    sm = [six(w) for w in m.d["colour and weak"]]
    h = hnf([*m.v, *m.R, m.W, *sm])
    base = [coords(h, r) for r in [*m.R, *sm, m.W]]
    blocks = [[m.v[i] for i in m.ne]]
    known = set()
    for x in KINDS.values():
        neg = tuple(-a for a in x)
        blocks += [[m.v[i] for i in m.by[x]], [[-a for a in m.v[i]] for i in m.by.get(neg, [])]]
        known |= {x, (x[1], x[0], x[2], -x[3])}
    rest = {x for x in m.lab if any(x) and min(x[:3]) >= 0} - known
    cols, rows, piv = [coords(h, v) for b in blocks for v in b], [], []
    for z in nullp(base, len(h), p):
        r = q = [dot(z, c, p) for c in cols]
        q = q[: len(m.ne)]
        for k, y in piv:
            q = [(a - q[k] * b) % p for a, b in zip(q, y, strict=True)]
        k = next((i for i, a in enumerate(q) if a), None)
        if k is None:
            continue
        iv = pow(q[k], -1, p)
        piv.append((k, [a * iv % p for a in q]))
        rows.append(r)
    return np.array(rows), [len(b) for b in blocks], rest


def two(a, size):
    """Order 2: same lines as the C program."""
    n, off = len(a), np.r_[0, np.cumsum(size)]
    dg = np.array(list(itertools.product((0, 1), repeat=n)))
    v = (dg @ a) % 2
    e = np.array([[(v[:, off[2 * k + 1] : off[2 * k + 2]] == q).sum(1) - (v[:, off[2 * k + 2] : off[2 * k + 3]] == q).sum(1) for q in (0, 1)] for k in range(len(KINDS))])
    ok, out = np.flatnonzero((e >= 0).all((0, 1))), []
    for i in ok:
        Q, u, d, L, E = e[:5, :, i]
        pr = lambda x, a, b: int(x[a] * (x[a] - 1) // 2 if a == b else x[a] * x[b])
        R = range(2)
        o = [sum(u[(a + b) % 2] * pr(d, a, b) for a in R for b in R if a <= b), sum(Q[a] * d[b] * L[(a + b) % 2] for a in R for b in R), sum(E[(a + b) % 2] * pr(L, a, b) for a in R for b in R if a <= b),
             sum(Q[a] * Q[b] * Q[c] * L[(a + b + c) % 2] for a in R for b in R for c in R), sum(pr(u, a, b) * d[c] * E[(a + b + c) % 2] for a in R for b in R for c in R if a <= b)]  # fmt: skip
        out.append((tuple(dg[i].tolist()), int((v[i, : size[0]] == 0).sum()), tuple(tuple(x.tolist()) for x in e[:5, :, i]), tuple(map(int, o))))
    return out


def three(a, size, binary, box):
    box.write_text(f"{len(a)} {a.shape[1]} {len(KINDS)}\n{' '.join(map(str, size))}\n" + "\n".join(" ".join(map(str, r)) for r in a.tolist()) + "\n")
    p = subprocess.run([binary, str(box)], capture_output=True, text=True, check=True)
    print(p.stderr.strip())
    out = []
    for l in p.stdout.splitlines():
        w = l.split()
        out.append((tuple(map(int, w[0])), int(w[1]), tuple(tuple(map(int, x)) for x in w[2:7]), tuple(map(int, w[7:]))))
    return out


if __name__ == "__main__":
    m, t0, res = Model(km.DATA / "t3_vacuum_table.json.gz"), time.time(), {}
    T = Torus(m)
    for p in (2, 3):
        a, size, rest = matrix(m, p)
        assert all(x[2] == 1 and not x[0] and not x[1] and not x[3] or tuple([x[1], x[0], x[2], -x[3]]) == x for x in rest), rest
        rows = two(a, size) if p == 2 else three(a, size, sys.argv[1], Path(sys.argv[2]) / "three.in")
        print("order", p, "digits", len(a), "| characters with no negative index", len(rows), round(time.time() - t0), "s", flush=True)
        f = lambda e: " ".join(k + "/".join(map(str, sorted((x for x in y if x), reverse=True))) for k, y in zip("QudLe", e, strict=True))  # noqa: B023
        cl, neutral = {}, a[:, : size[0]]
        for dg, n, e, o in rows:
            bad = tuple(x for x, y in zip(OPS, o, strict=True) if y == 0)
            cl.setdefault((f(e), bad), []).append((dg, n))
        out = []
        for (s, bad), l in sorted(cl.items(), key=lambda x: -len(x[0][1])):
            sizes, flat = Counter(n for _, n in l), None
            for n in sorted(sizes, reverse=True) if bad else []:
                seen = 0
                for dg, k in l:
                    if k != n or seen > 200:
                        continue
                    seen += 1
                    on = (np.array(dg) @ neutral) % p == 0
                    if on.sum() > T.k and T.alive(on) is not None:
                        flat = [n, "".join(map(str, dg))]
                        break
                if flat:
                    break
            out.append({"families": s, "forbidden for the families": bad, "characters": len(l), "neutral fields kept": dict(sorted(sizes.items())), "largest with D = 0": flat})
            if bad or p == 2:
                print("  ", json.dumps(out[-1]), round(time.time() - t0), "s", flush=True)
        res[str(p)] = {"digits": len(a), "no negative index": len(rows), "classes": out}
        Path(sys.argv[3]).write_text(json.dumps(res, indent=1))
