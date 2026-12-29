"""Right-moving rule on the three-family strings of the list of 891: which keep a cubic top.

For each string: fields with definite right momentum, cubic terms that pass the exact rule, the
family couplings (family family Higgs) and the cubic mass matrix of the Higgs multiplets.
Run: python m26_sweep.py OUT.json
"""

import ast
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import four_planes_cycle as cy
import four_planes_cycle_scan as scan
import four_planes_spectrum as sp
import m26_labels as lab
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data" / "four_planes_cycle.json"


def by_class(g, model, alg, total):
    """{class: multiplets} of a sector without cycle (turn different from zero)."""
    count = defaultdict(Counter)
    for q, triples in lab.blocks(g, model).items():
        for t in triples:
            count[lab.plane1(g, t, model)][q] += 1
    out = {}
    for c in (1, 2):
        d = {q: n // 3 for q, n in count[c].items()}
        assert all(n % 3 == 0 for n in count[c].values())
        out[c] = alg.multiplets(d) if d else []
    rest = Counter()
    for labels, dims, free, n in total:
        rest[labels, dims, free] += n
    for c in (1, 2):
        for labels, _, free, n in out[c]:
            key = next(
                k for k in rest if k[0] == labels and np.abs(np.subtract(k[2], free)).max() < 2e-3
            )
            rest[key] -= n
    assert all(n >= 0 for n in rest.values())
    out[0] = [(*k, n) for k, n in rest.items() if n]
    return out


def resolve(model, alg, fs):
    out, count = [], Counter()
    sectors = defaultdict(list)
    for f in fs:
        sectors[f[0]].append(f)
    for g, some in sectors.items():
        if g != (0, 0) and not g[0]:
            split = by_class(g, model, alg, [f[2:] for f in some])
            some = [
                (g, some[0][1], *m[:3], 1, c) for c in split for m in split[c] for _ in range(m[3])
            ]
        else:
            new = []
            for f in some:
                if g == (0, 0) or f[1][0] in (0, 3):
                    classes = [0] * f[5]
                else:
                    assert f[5] in (1, 2), f
                    classes = {1: (0,), 2: (1, 2)}[f[5]]
                new += [(*f[:5], 1, c) for c in classes]
            some = new
        for f in some:
            q = lab.top_weight(alg, f)
            right = lab.right_labels(g, f[1], q, model, f[6])
            kind = "x".join(map(str, f[3]))
            count[kind] += 1
            out.append(lab.Field(f"{kind}#{count[kind]}", g, f[1], f[2], f[3], f[4], right))
    return out


def cubic(fields, inv):
    n = len(fields)
    q = np.array([f.free for f in fields])
    old, new = [], []
    for a in range(n):
        for b in range(a, n):
            s = np.abs(q[a] + q[b] + q).max(1) < 2e-3
            for c in np.nonzero(s)[0]:
                if c < b:
                    continue
                x = fields[a], fields[b], fields[c]
                if not lab.group_ok(x) or any(sum(f.h[p] for f in x) != 3 for p in range(3)):
                    continue
                if not inv(*(f.labels for f in x)):
                    continue
                old.append((a, b, int(c)))
                if lab.right_ok(x):
                    new.append((a, b, int(c)))
    return old, new


def pattern(fields, t):
    return " ".join(sorted("x".join(map(str, fields[i].dims)) for i in t))


def main(path):
    first = (
        (np.array([1, 0, 0, 0, 0, 0]) / 3, scan.ZERO2, scan.ZERO2),
        (
            np.zeros(6),
            scan.ZERO2,
            scan.ZERO2,
        ),
    )
    tab = cy.table(first)
    models = scan.shifts()
    rows = []
    for s in json.load(open(DATA))["spectra"]:
        if ast.literal_eval(s["net"]) != ("families", 3):
            continue
        model = models[s["shift"]]
        alg, sec = sp.spectrum(model, tab, tuple(s["torsion"]))
        fields = resolve(model, alg, sp.fields(model, alg, sec))
        old, new = cubic(fields, sp.Invariants(alg))
        c0, c1 = Counter(pattern(fields, t) for t in old), Counter(pattern(fields, t) for t in new)
        s2 = [[round(float(x) * 3) for x in v] for y in model for v in y[1:]]
        rows.append(
            {
                "shift": s["shift"],
                "torsion": s["torsion"],
                "group": alg.names,
                "strings": s["strings"],
                "shifts of the A2": s2,
                "fields": dict(Counter("x".join(map(str, f.dims)) for f in fields)),
                "old": len(old),
                "exact": len(new),
                "terms": {k: [c0[k], c1[k]] for k in sorted(c0)},
            }
        )
        r = rows[-1]
        print(r["shift"], r["torsion"], *alg.names, s2, r["fields"], len(old), "->", len(new))
        print("    ", {k: v for k, v in r["terms"].items() if "16" in k or "27" in k or "10x" in k})
        sys.stdout.flush()
    json.dump(rows, open(path, "w"), indent=0)


if __name__ == "__main__":
    main(sys.argv[1])
