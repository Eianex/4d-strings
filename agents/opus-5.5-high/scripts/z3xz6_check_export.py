"""Writes data/z3xz6_check_fields.json: definition, the nine models of each (h, s), every chiral
field with exact charges, the selection rules and the lowest orders of the pairs (A6, B10).

Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE
"""

import itertools
import json
import sys
from fractions import Fraction as Fr

import numpy as np
import sympy as sp
import z3xz6_check_content as ct
import z3xz6_check_fields as zf
import z3xz6_check_orders as zo
import z3xz6_check_spectrum as z

G24 = np.kron(np.eye(4, dtype=np.int64), z.C)
RULES = [
    [
        "G",
        "The 24 integers `charge` of the fields add up to zero (all 14 Cartan charges).",
        "symbolic: momentum conservation of the left bosons",
    ],
    [
        "NA",
        "The monomial appears in a singlet of the full non-abelian group, colour and weak "
        "included; e.g. two copies of one SU(2) doublet with nothing else give zero.",
        "symbolic; tested by the kernel of the raising operators",
    ],
    [
        "S",
        "The sectors add up to (0 mod 6, 0 mod 3).",
        "symbolic: quantum symmetry of the orbifold",
    ],
    [
        "R",
        "Order n: sum of R = (1,1,1) + m with integers m_i >= 0 and sum m = n - 3.",
        "symbolic: H-momentum with n - 3 picture changes; each acts on one plane",
    ],
    [
        "P",
        "sum of P_R + (m_i vectors of S_i, i = 1, 2, 3) = 0. S_i: nine roots of the right E6 with "  # noqa: E501
        "a.V_g + r_g^i integer for both generators (`S`).",
        "symbolic as a necessary condition (P_R is a free-boson momentum in the basis where the "
        "right rotations are shifts); that all nine roots appear in the current is assumed, which can "  # noqa: E501
        "only allow too much",
    ],
    [
        "N",
        "If no field is in a sector with odd n1: some choice of signs makes the `odd` vectors add "  # noqa: E501
        "up to zero.",
        "symbolic, necessary; the sum over choices may still cancel",
    ],
]


def rational(v, m):
    """Exact t (24 rationals, in the span of the charges) with t G q_i = m_i for all rows q."""  # noqa: E501
    q = sp.Matrix(v.tolist())
    _, piv = q.T.rref()
    b = q.extract(list(piv), list(range(24)))
    g = b * sp.Matrix(G24.tolist()) * b.T
    c = g.LUsolve(sp.Matrix([m[i] for i in piv]))
    t = c.T * b
    assert (t * sp.Matrix(G24.tolist()) * q.T - sp.Matrix([list(m)])).is_zero_matrix
    return t, b


def u1_basis(f):
    """Orthogonal U(1) generators: 6Y, the anomalous one, the rest; scaled to coprime integers."""
    q = np.array([x.charge for x in f.f], dtype=np.int64)
    y, b = rational(q, [x.lab[3] for x in f.f])
    g = sp.Matrix(G24.tolist())
    tr = sp.Matrix([[int(a) for a in q.sum(0)]])
    roots = [c for n in f.ch for (c, r) in f.ch[n] if r[0] == 1]
    have = [sp.Matrix([list(map(int, r))]) for r in roots]
    used = []

    def orth(v, basis):
        for w in basis:
            v = v - (v * g * w.T)[0] / (w * g * w.T)[0] * w
        return v

    for r in have:
        o = orth(r, used)
        if any(o):
            used.append(o)
    rank = len(used)
    out = []
    for v in (y, tr, *(b[i, :] for i in range(b.rows))):
        o = orth(v, used)
        if any(o):
            used.append(o)
            s = [(o * g * sp.Matrix(x.tolist()))[0] for x in q]
            k = sp.gcd_list(s)
            out.append((o / k, [int(a / k) for a in s]))
    assert len(used) == b.rows == 14
    assert out[0][1] == [x.lab[3] for x in f.f] or max(map(abs, out[0][1])) <= 6
    return out, rank


def hidden_labels(f, i, simple):
    c = np.array(f.f[i].charge)
    return [round(float(2 * (c @ G24 @ a) / (a @ G24 @ a))) for a in simple]


def model(name):
    kap, lift = ct.CHOICE[name]
    f = zf.Fields(name)
    row = z.stored(name)["row"]
    fr = ct.frame(name)
    v = np.array([c for n in f.ch for (c, r) in f.ch[n] if r[0] == 1])
    fs = ct.factors(ct.embed(v))
    simple, group = [], []
    for nm, lev, s in fs:
        sr = ct.simple_roots(s)
        idx = [int(np.argmin(np.abs(ct.embed(v) - a).max(1))) for a in sr]
        sm = any(np.abs(s - a).max(1).min() < 1e-5 for a in fr[:3])
        group.append(
            {
                "factor": nm,
                "level": lev,
                "Standard Model": bool(sm),
                "simple roots (charge units)": [
                    v[k][[*range(6), *range(12, 24)]].tolist() for k in idx
                ],
            }
        )
        simple += [v[k] for k in idx]
    u1, _ = u1_basis(f)
    comp = list(range(len(f.f)))

    def find(i):
        while comp[i] != i:
            i = comp[i]
        return i

    for t in zo.lowering(f):
        for i, j in t.items():
            comp[find(i)] = find(j)
    fields = []
    for i, x in enumerate(f.f):
        phase = []
        for g in range(2):
            a = Fr(int(np.array(x.charge) @ G24 @ f.m.h[g]), 2 * z.U**2)
            b = Fr(int((np.array(x.n) @ f.m.h) @ G24 @ f.m.h[g]), 2 * z.U**2)
            phase.append(str((a - b) % 1))
        fields.append(
            {
                "id": i,
                "multiplet": find(i),
                "sector": list(x.n),
                "SM weight (l1, l2, 2T3, 6Y)": list(x.lab),
                "Dynkin labels": hidden_labels(f, i, simple),
                "U1": [s[i] for _, s in u1],
                "charge": [x.charge[k] for k in (*range(6), *range(12, 24))],
                "odd": list(x.odd),
                "3R": x.r.tolist(),
                "3P_R": x.pr.tolist(),
                "left phase": phase,
            }
        )
    nine = []
    for k, li in itertools.product(range(3), range(3)):
        ch, _ = z.build(name, k, li).spectrum()
        c = ct.total(ct.table(name, ch, -0.5))
        nine.append(
            {
                "torsion": k,
                "lift": li,
                "used": (k, li) == (kap, lift),
                "net (l1, l2, 2T, 6Y)": {str(a): b for a, b in ct.net(c).items()},
                "all": {str(a): b for a, b in sorted(c.items(), reverse=True)},
            }
        )
    kmax = 5 if name == "A6" else 6
    s = zo.true_singlets(f)
    search, orders = zo.Search(f, s, kmax), {}
    for w, (a, b) in sorted(zo.pair_types(f).items(), reverse=True):
        order, ex = {}, {}
        for (i, u), (j, t) in itertools.product(enumerate(a), enumerate(b)):
            r = search.lowest((u, t)) or (
                zo.Search(f, s, 8).lowest((u, t)) if len(a) == 1 else None
            )
            if r:
                order[i, j], ex[i, j] = r
        if w[3] == 0 and w[2] == 1:
            rk = {k: 2 * n for k, n in zo.pairs_by_k(order, len(a), f, a, b, kmax).items()}
        else:
            rk = zo.rank_by_k(order, len(a), len(b), 8)
        orders[str(w)] = {
            "rows": a,
            "columns": b,
            "rank of the allowed matrix by k": rk,
            "entries [row id, column id, k, singlet ids]": [
                [a[i], b[j], order[i, j], list(ex[i, j][2:])] for i, j in sorted(order)
            ],
        }
    return {
        "definition": {k: row[k] for k in ("case", "216 h", "216 s")}
        | {
            "torsion t": str(f.m.t),
            "torsion index": kap,
            "lift": lift,
            "right theta (V, r)": [[str(a) for a in f.m.vrf[0]], [str(a) for a in f.m.rf[0]]],
            "right phi (V, r)": [[str(a) for a in f.m.vrf[1]], [str(a) for a in f.m.rf[1]]],
        },
        "S": [(s // 3).tolist() for s in f.s],
        "group": group,
        "U1 generators (charge units, first 6Y, second anomalous)": [
            [str(a) for i, a in enumerate(o) if i < 6 or i >= 12] for o, _ in u1
        ],
        "nine models": nine,
        "fields": fields,
        "singlet ids": s,
        "largest k searched": f"{kmax} (8 for the weak triplet of A6)",
        "orders": orders,
    }


def main():
    out = {
        "note": "Task z3xz6-check. Left-handed chiral multiplets, one row for each component. "
        "Coordinates: block 0 (equal to block 1), block 2, block 3 of N(E6^4), coefficients of the "  # noqa: E501
        "simple roots (nodes 1-3-4-5-6, 2 on 4), nu-even part of P_L times 432. Product: "
        "p.q = 2 p0 C q0 + p2 C q2 + p3 C q3, C the E6 Cartan matrix. `odd`: nu-odd part, all 24 "  # noqa: E501
        "coordinates, times 2592. `3P_R`: right momentum in the shift basis, root coordinates. "
        "Space-group labels: none beyond P_L and P_R, because each state has one P_R and nu has "
        "one fixed point. Total phase of a physical state under theta and phi is 1; `left phase` is "  # noqa: E501
        "the part h.(P_L - (W_n)_L/2) mod 1, the right side (and nu) carry the opposite. Dynkin labels "  # noqa: E501
        "in the order of the simple roots of `group`. k = number of singlet vevs; the order of the "  # noqa: E501
        "term is k + 2. Allowed does not mean that the coefficient is not zero.",
        "lift": "0: the lifts treated alike by P -> -P (as in z3xz6.json). 1 and 2 are the same as "
        "lift 0 with h replaced by h + w and h - w, w the glue class of the spacetime A2 (checked "
        "in A6: z3xz6_check_validate.py lift; the torsion index is relabelled).",
        "rules": [dict(zip(("name", "rule", "status"), r, strict=True)) for r in RULES],
        "B10 warning": "No D-flat direction made of Standard Model singlets exists in B10 "
        "(z3xz6_check_flat.py certificate, descend).",
    }
    for name in ("A6", "B10"):
        out[name] = model(name)
        print(name, len(out[name]["fields"]), flush=True)
    p = z.HERE / "data/z3xz6_check_fields.json"
    p.write_text(
        json.dumps(out, separators=(",", ":"), default=int) + "\n", encoding="utf8", newline="\n"
    )
    print(p.stat().st_size)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf8")
    main()
