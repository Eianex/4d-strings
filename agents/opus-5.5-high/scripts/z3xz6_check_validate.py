"""Validation of z3xz6_check_spectrum.py on models with known exact spectra (task z3xz6-check).

`engine`    three stored shifts of e6_next_class.json with right twists Z6-I, Z6-II and Z3: my
            massless spectrum against the modular engine of the repository (strings4d.front_a3),
            state by state: twisted sector, 14 charges, helicity.
`quotient`  the two-generator model with 314 Weyl fermions of quotient-three (data/
            quotient_three.json of that branch): group, N, vectors and Weyl fermions by sector.
`lift`      lifts 1, 2 of A6 are lift 0 with h shifted by the glue class of the spacetime A2.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE MODE
"""

import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_spectrum as z


def mine(case, h, kind):
    m = z.Model(case, [(6, h, 1)], kind=kind)
    ch, ne = m.spectrum()
    out = Counter()
    for (n,), c in ch.items():
        for (q, r), x in c.items():
            out[n, q, float(r[0])] += x
    for (n,), c in ne.items():
        for (k, r), x in c.items():
            if k == "spacetime":  # graviton multiplet: the engine lists it apart
                continue
            out[n, (0,) * 24, float(r[0])] += x
    return out


def theirs(case, h, kind):
    import e6_next_class as nc
    import verify_sixa_frames as vf

    from strings4d import front_a3 as fa

    if kind == "Z3":
        vf.register("Z3")
    o = nc.orbifold(nc.model(case, kind), [Fr(int(x), z.U) for x in h], kind)
    base = np.array(o.base.tolist(), float)[:, :24]
    gi = np.linalg.inv(np.array(o.I.G.tolist(), float))
    out = Counter()
    for k, st in fa.spectrum(o).items():
        for (c, r, _), n in st.items():
            q = np.array([float(x) for x in c]) @ gi @ base * 2 * z.U
            y = np.round(q).astype(int)
            assert np.abs(q - y).max() < 1e-4
            out[k, tuple(y.tolist()), float(r[0])] += n
    return out, fa.supersymmetries(o, fa.spectrum(o)), fa.tachyons(o)


def engine():
    d = json.loads((z.HERE / "data/e6_next_class.json").read_text(encoding="utf8"))["direct"]
    done = set()
    for x in d:
        for kind in ("Z6-I", "Z6-II", "Z3"):
            if kind in done or (kind != "Z3" and x["twist"] != kind):
                continue
            h = [12 * a for a in x["18 h"]]
            a = mine(x["case"], h, kind)
            b, susy, tach = theirs(x["case"], h, kind)
            best = None
            for s, c, e in ((s, c, e) for s in (1, -1) for c in (1, -1) for e in (1, -1)):
                t = Counter()
                for (k, q, r), n in a.items():
                    t[s * k % 6, tuple(c * v for v in q), e * r] += n
                diff = sum(abs(t[y] - b[y]) for y in set(t) | set(b))
                best = diff if best is None else min(best, diff)
            done.add(kind)
            print(
                x["case"],
                kind,
                x["group"],
                "| states mine, engine",
                sum(a.values()),
                sum(b.values()),
                "| different (sector, 14 charges, helicity) keys",
                len(a),
                "| sum of |differences|",
                best,
                "| engine N, tachyons",
                susy,
                tach,
                flush=True,
            )


def quotient(path):
    x = json.load(open(path, encoding="utf8"))["model"]
    for t in range(3):
        m = z.Model(x["case"], [(6, x["216 h"], 1), (3, x["216 s"], 0)], t, kind="Z6-I")
        ch, ne = m.spectrum()
        s = z.summary(ch, ne)
        r = ct.embed([c for n in ch for (c, h), k in ch[n].items() for _ in range(k) if h[0] == 1])
        print(
            "torsion", t, "group", [(n, k) for n, k, _ in ct.factors(r)], "charged vectors", len(r)
        )
        for hel in (-0.5, 0.5):
            c = Counter()
            for part in (ch, ne):
                for n, k in part.items():
                    for (q, h), v in k.items():
                        if h[0] == hel and q != "spacetime":
                            c[min(n[0], 6 - n[0])] += v
            print("  helicity", hel, "by power of theta", dict(c), "sum", sum(c.values()))
        print("  N", s["gravitini (helicity +3/2)"])
    dim = {
        (0, 0, 0): 1,
        (0, 0, 2): 3,
        (0, 1, 1): 6,
        (1, 0, 0): 3,
        (1, 0, 1): 6,
        (1, 1, 0): 8,
        (0, 0, 1): 2,
        (0, 1, 0): 3,
    }
    for k, v in x["left-handed (l1, l2, 2T, 6Y) by sector"].items():
        print("  stored", k, sum(dim[eval(a)[:3]] * b for a, b in v.items()))


def lift():
    row = z.stored("A6")["row"]

    def charges(m):
        ch, _ = m.spectrum()
        return Counter((q, k) for c in ch.values() for (q, r), k in c.items() if r[0] == -0.5)

    nine = {(k, i): charges(z.build("A6", k, i)) for k in range(3) for i in range(3)}
    p = z.Block(True, False, np.zeros(6)).p
    for sign in (1, -1):
        h = np.array(row["216 h"])
        h[12:18] += np.round(sign * np.eye(6)[2] @ p * z.U).astype(int)
        for k in range(3):
            c = charges(z.Model("A", [(6, h.tolist(), 1), (3, row["216 s"], 0)], k))
            print(
                "h + w" if sign > 0 else "h - w",
                "torsion",
                k,
                "= (torsion, lift)",
                [x for x, y in nine.items() if y == c],
            )


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf8")
    {"engine": engine, "quotient": quotient, "lift": lift}[sys.argv[1]](*sys.argv[2:])
