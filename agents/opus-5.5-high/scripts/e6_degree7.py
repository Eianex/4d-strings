"""Degree 7 on the directions R6014 and R6017 of the E6 transposition witness.

Only multisets with at least ``n - off`` fields switched on are built (meet in the middle), then
filtered by charges, point group, H-momentum and the complete right-momentum rule (R6016).
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_degree7.py [--all-shifts]
"""

import itertools
import sys
from collections import Counter, defaultdict

import e6_exotics_momentum as em
import e6_yukawa_vacuum as yv
import exotics as ex
import numpy as np

from strings4d import e6_three_three_one as m


def multisets(prog, on, n, off):
    """Allowed multisets of ``n`` fields with exactly ``off`` of them outside ``on`` (indices)."""
    fs = prog.model.fs
    out = [i for i in range(len(fs)) if i not in on]

    def tot(c):
        return tuple(sum(fs[i].qi[k] for i in c) for k in range(12))

    a = (n - off) // 2
    left = defaultdict(list)
    for c in itertools.combinations_with_replacement(sorted(on), a):
        left[tot(c)].append(c)
    half = defaultdict(set)
    for c in itertools.combinations_with_replacement(sorted(on), n - off - a):
        half[tot(c)].add(c)
    full = defaultdict(set)
    want = defaultdict(list)
    for o in itertools.combinations_with_replacement(out, off):
        want[tuple(-x for x in tot(o))].append(o)
    for q1, l1 in left.items():
        for q2, l2 in half.items():
            q = tuple(x + y for x, y in zip(q1, q2, strict=True))
            if q in want:
                full[q].update(tuple(sorted(x + y)) for x in l1 for y in l2)
    for q, cs in full.items():
        for c in cs:
            for o in want[q]:
                k = [fs[i] for i in c + o]
                if (sum(f.tw for f in k) % 6 == 0 and m.h_momentum_ok([f.r for f in k])
                        and em.allowed(k, prog.classes)):
                    yield c + o


def f_terms(prog, vev, n):
    """{(monomial): field} of the degree-n terms with a nonzero F-term on the direction."""
    mo, bad, count = prog.model, {}, Counter()
    for off in (0, 1):
        for c in multisets(prog, vev, n, off):
            count[off] += 1
            for t in ex.contractions(mo.fs, c):
                tens = [vev.get(i) for i in t.slots]
                for s in ([n - 1] if off else range(n)):
                    g = ex.evaluate(t, tens, (s,))
                    f = mo.fs[t.slots[s]]
                    if f.dim == 9:
                        g = g - np.eye(3) * np.trace(g) / 3
                    if abs(g).max() > 1e-9:
                        bad.setdefault(tuple(mo.fs[i].name for i in c), set()).add(f.name)
    return bad, count


def analyse(prog, name, on, n=7):
    sq, nu1 = prog.exact(on)
    vev = prog.vevs(on, sq, np.random.default_rng(2))
    bad, count = f_terms(prog, vev, n)
    print(f"  {name}: extra U(1) {nu1}; degree {n} multisets with 0 / 1 fields off:",
          count[0], count[1], "with an F-term:", len(bad), flush=True)
    kinds = Counter()
    for k in bad:
        kinds[" ".join(sorted(x if x[0] != "X" else "F" for x in k))] += 1
    for k, v in kinds.most_common(12):
        print("     ", v, k)
    return bad


def r6017(prog):
    aw = [n for n in prog.cats["Aw"] if n.startswith("A0")]
    return prog.solve([aw], min_family=9)


def main(all_shifts=False):
    for key in (m.load() if all_shifts else [ex.CANON]):
        prog = yv.Program(key)
        print("\n==", key, flush=True)
        analyse(prog, "R6017", r6017(prog))
        if key == ex.CANON:
            d = {8: 0, 3: 0, 0: 0, 1: 1, 7: 1, 5: 1, 4: 2, 2: 2, 6: 2}
            analyse(prog, "R6014", [(n, None) for n in ("S3_1", "S3_2", "S3_7", "U2_1", "U2_6")]
                    + [(f"X2_{i}", g) for i, g in d.items()])


if __name__ == "__main__":
    main("--all-shifts" in sys.argv)
