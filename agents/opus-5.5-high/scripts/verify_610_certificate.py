"""Certificate of the electric charges of model 610 (R6050): integer arithmetic only.

The data file holds every massless fermion of helicity +1/2 and every massless scalar of the
sectors theta^a h^al (a = 0..3; those with a = 1, 2 have their conjugates in a = 5, 4) with the
14 charges times 6, from verify_610_hamiltonian.py. Without arguments the script reads the file and
checks, with full Dynkin labels (l1, l2) of colour, lw of weak and ONE sign for all the states,

    6 Y + 3 lw + 2 (l1 - l2) = 0 mod 6,

and that the same number is 6 F.q with F an integer vector of I, F^2 = 4. `lattice` checks what
extends this to the massive states and to every sector: F = t/3 + T3 + Y as vectors, F in I,
F.h_theta and F.delta integers. h6 = 6 x the pairings of h_theta with the basis of I.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts
    python .../verify_610_certificate.py [--write ORB.pkl]
"""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data" / "verify_610_certificate.json"
Y6 = (0, 0, 0, 0, -3, -4, 1, -2, 5, -1, -6, 0, 0, 0)
F = (0, 0, 0, 0, -1, 0, -1, -1, 2, -1, -1, 0, 0, 0)
RHO = [((0, 0), 1), ((2, -1), -1), ((-1, 2), -1), ((3, 0), 1), ((0, 3), 1), ((2, 2), -1)]


def write(orb_file):
    import pickle

    import numpy as np
    import verify_610_hamiltonian as vh
    orb = pickle.loads(Path(orb_file).read_bytes())["orb"]
    model = vh.Model(orb, vh.D610, 1)
    model.seen = Counter()
    raw = json.loads(DATA.with_name("e6_no_susy_orbits.json").read_text())
    scal, ferm = [], Counter()
    for a in range(4):
        for al in (0, 1):
            c = Counter()
            for (q, r), n in model.states(a, al).items():
                r0 = -r[0]                             # labels r of the stored spectrum
                if r0 == 0:
                    c[tuple(map(int, q))] += n
                elif abs(r0) == 3 and (a in (1, 2) or r0 > 0):
                    ferm[tuple(int(x) * (1 if r0 > 0 else -1) for x in q)] += n
            scal += [[a, al, n, *q] for q, n in sorted(c.items())]
    old = next(m for m in raw["models"] if m["index"] == 610)
    ref = Counter()
    for x, n in old["weyl"]:
        ref[tuple(int(6 * Fr(y)) for y in x.split())] += n
    print("fermions equal to the stored ones of R6050:", ref == ferm)
    lines = {"colour": [[int(x) for x in v] for v in raw["simple"][2]],
             "weak_factor": raw["simple"][1], "d": old["d"],
             "ginv6": [[round(6 * x) for x in r] for r in raw["ginv"]],
             "h6": [round(6 * float(x)) for x in np.array(
                 [float(x) for x in orb.I.coords(orb.h)]) @ np.array(orb.I.G.tolist(), float)],
             "fermions": [[n, *q] for q, n in sorted(ferm.items())], "scalars": scal}
    DATA.write_text(json.dumps(lines, separators=(",", ":")) + "\n")


def lattice():
    """(F - (t/3 + T3 + Y) as a vector, F^2, k_Y, F.h_theta, F.delta), exact."""
    import sympy as sp
    raw = json.loads(DATA.read_text())
    gi = sp.Matrix(raw["ginv6"]) / 6
    g = gi.inv()
    r1, r2 = (sp.Matrix([r]) for r in raw["colour"])
    f, y, d = sp.Matrix([F]), sp.Matrix([Y6]) / 6, sp.Matrix([raw["d"]]) / 2
    a, b = (sp.Matrix([r]) for r in raw["weak_factor"])
    weak = next(r for r in (a, b, a + b) if (r * d.T)[0].is_integer)
    if (weak * f.T)[0] < 0:
        weak = -weak

    def co(r):                                         # coroot in the basis of I
        return 2 * r * gi / (r * gi * r.T)[0]
    rest = f - (co(r1) + 2 * co(r2)) / 3 - co(weak) / 2 - y
    return (rest.is_zero_matrix, (f * g * f.T)[0], 2 * (y * g * y.T)[0],
            (f * sp.Matrix(raw["h6"]))[0] / 6, (f * g * d.T)[0])


def check():
    raw = json.loads(DATA.read_text())
    gi = raw["ginv6"]

    def ip(x, y):                                      # 6 x.y
        return sum(x[i] * gi[i][j] * y[j] for i in range(14) for j in range(14))
    colour = raw["colour"]
    a, b = raw["weak_factor"]
    weak = next(r for r in (a, b, [x + y for x, y in zip(a, b, strict=True)])
                if sum(x * y for x, y in zip(r, raw["d"], strict=True)) % 2 == 0)
    if ip(weak, F) < 0:                                # the root for which F = t/3 + T3 + Y
        weak = [-x for x in weak]
    assert all(sum(x * y for x, y in zip(r, Y6, strict=True)) == 0 for r in (*colour, weak))

    def labels(q):                                     # q = 6 x charges
        out = [Fr(2 * ip(q, r), 6 * ip(r, r)) for r in (*colour, weak)]
        out.append(Fr(sum(x * y for x, y in zip(q, Y6, strict=True)), 6))
        assert all(x.denominator == 1 for x in out)
        return tuple(map(int, out))
    result = {}
    states = {"fermions": [(n, q) for n, *q in raw["fermions"]], "scalars": []}
    for s, _, n, *q in raw["scalars"]:
        states["scalars"].append((n, q))
        if s in (1, 2):
            states["scalars"].append((n, [-x for x in q]))
    for name, st in states.items():
        bad, w = Counter(), defaultdict(Counter)
        for n, q in st:
            l1, l2, lw, y = labels(q)
            for sign in (1, -1):
                bad[sign] += n * ((y + 3 * lw + sign * 2 * (l1 - l2)) % 6 != 0)
            total = sum(x * v for x, v in zip(q, F, strict=True))          # 6 F.q
            assert total == y + 3 * lw + 2 * (l1 + 2 * l2) and total % 6 == 0
            w[y][l1, l2, lw] += n
        out = {}
        for y, c in w.items():
            for l1, l2, lw in list(c):
                if min(l1, l2, lw) >= 0:
                    m = sum(e * (c[l1 + p, l2 + r, lw] - c[l1 + p, l2 + r, lw + 2])
                            for (p, r), e in RHO)
                    if m:
                        out[l1, l2, lw, y] = m
        result[name] = sum(n for n, _ in st), dict(bad), dict(sorted(out.items()))
    return result


if __name__ == "__main__":
    if "--write" in sys.argv:
        write(sys.argv[-1])
    print("F = t/3 + T3 + Y, F^2, k_Y, F.h, F.delta:", *lattice())
    for name, (total, bad, reps) in check().items():
        print(name, total, "violations with sign +1, -1:", bad)
        for (l1, l2, lw, y), m in reps.items():
            print(f"   ({l1},{l2};{lw}) 6Y = {y:+d}: {m}")
