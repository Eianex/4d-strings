"""Controls of task z3xz6-search.
`moves CASE N`   for N random classes: the nine spectra (torsion, lift) of (h, s) as a set are
the same for
                 (h, -s), (h, s + 4 h), (h, s + w) and (h g, s g), g random automorphisms; also
                 the relation
                 charged left-handed fields = 3 x charged vectors + 222.
`known`          every colour-test spectrum of the 33 stored rows of z3xz6.json (nine variants)
is among
                 the spectra found by z3xz6_search_y.py.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE MODE DIR ...
"""

import json
import sys
from collections import Counter

import e6_z6i_scan as sc
import numpy as np
import z3xz6_check_spectrum as z
import z3xz6_groups as gr
import z3xz6_index as zx
import z3xz6_search_y as sy


def nine(case, h, s, test=None):
    """Multiset of the fingerprints of the nine variants, up to conjugation of all charges."""
    out, w = Counter(), zx.class_vector(case).ravel()
    for lift in (0, 1, -1):
        for kappa in range(3):
            m = zx.Model(case, h + lift * w, s, kappa)
            if m.gravitini(m.extra_susy()):
                out["N > 1"] += 1
                continue
            v, _ = m.vectors()
            if test is not None and len(v):
                test[round(sy.fields(m)[1].sum()) - 3 * len(v)] += 1
            if len(v) == 0:
                v = np.zeros((1, 18))
            out[sy.fingerprint(sy.Spec(*sy.fields(m), v))] += 1
    return out


def moves(path, case, count):
    d, rng, sp = np.load(path), np.random.default_rng(2), sc.space(case)
    b, stat, test, w = d["basis"], Counter(), Counter(), zx.class_vector(case).ravel()
    for i in rng.integers(0, len(d["rows"]), int(count)):
        h, s = gr.shifts(d["rows"][i], b)
        a = nine(case, h, s, test)
        g = np.eye(14)
        for j in rng.integers(0, len(sp.gens), 30):
            g = g @ sp.gens[j]
        hg, sg = (x @ sc.G24 @ b.T @ np.linalg.inv(sp.g) @ g @ b for x in (h, s))
        for name, x in (
            ("-s", (h, -s)),
            ("s + 4h", (h, s + 4 * h)),
            ("s + w", (h, s + w)),
            ("automorphism", (hg, sg)),
        ):
            stat[name, nine(case, *x) == a] += 1
        zx.free_memory()
    print(case, dict(stat), "fields - 3 vectors:", dict(test))


def known(folder):
    seen = {}
    for c in "AB":
        for f, m in json.load(open(f"{folder}/y{c}.jsonl.seen", encoding="utf8")):
            seen[c, f] = m[0]
    stat = Counter()
    for r in json.loads((z.HERE / "data/z3xz6.json").read_text(encoding="utf8"))["levels sample"][
        "rows"
    ]:
        c, h, s = r["case"], np.array(r["216 h"]) / 216, np.array(r["216 s"]) / 216
        w = zx.class_vector(c).ravel()
        for lift in (0, 1, -1):
            for kappa in range(3):
                m = zx.Model(c, h + lift * w, s, kappa)
                v, _ = m.vectors()
                x = sy.Spec(v, np.ones(len(v)), v)
                fr = [co for k, co in x.frames() if x.level(k[0], "A2") == x.level(k[1], "A1") == 2]
                if any(sy.colour(m.net(), co) for co in fr):
                    f = sy.fingerprint(sy.Spec(*sy.fields(m), v))
                    stat[c, (c, f) in seen] += 1
    print("spectra of the stored rows that pass the colour test, found in the list:", dict(stat))


if __name__ == "__main__":
    {"moves": moves, "known": known}[sys.argv[1]](*sys.argv[2:])
