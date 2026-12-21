"""R225-: every rule-passing mass monomial X_i Xbar_j prod phi^n of the R175 vacuum at P2.

Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/astra-line11.md.

For every SM-vector-like class of the P2 vacuum (tests/data/astra_line9_p2_vacuum.json) and every
pair (X_i, Xbar_j), lists every rule-passing monomial X_i Xbar_j prod phi_k with 1..6 vevs
(degree 3..8; exotic_masses.rules_ok), as the multiset of vev indices k (order of the stored
vacuum). That is all the gauge-running estimate of strings4d.gauge_running needs: with
eps_k^2 = a w_k (w_k D-flat |vev|^2 weights) the entry is ~ M max over monomials of prod eps_k,
for any choice of D-flat weights. The u1 charges of the vevs and the anomalous direction are
stored too, so other D-flat weights can be sampled without the lattice.

Usage: python scripts/astra_line11_edges.py OUT.json    (about 3 min on one CPU)
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests")]

import strings4d.exotic_masses as E  # noqa: E402


def class_edges(fs, xs, xbs, S, tab, self_conj):
    """{(r, c): [rule-passing vev multisets]} of X_r Xbar_c prod phi, rows xs, columns xbs
    (for a self-conjugate class only r < c)."""
    out = {}
    for r, i in enumerate(xs):
        for c, j in enumerate(xbs):
            if self_conj and c <= r:
                continue
            tgt = tuple(-(a + b) for a, b in zip(fs[i].u1, fs[j].u1, strict=True))
            mons = [list(ms) for ms in tab.find(tgt, 1, 6)
                    if E.rules_ok(E._parts([fs[i], fs[j]], ms, S)) == "pass"]
            if mons:
                out[r, c] = mons
    return out


def main():
    import test_astra_line9 as T
    t0 = time.time()
    d = T.p2()
    fs, kf, _, S, rec = T._vacuum()
    tab = E.VevTable(S, 6)
    classes = []
    for key, xs, xbs in E.mass_classes(fs, kf, 2, 1):
        sc = xs is xbs
        ed = class_edges(fs, xs, xbs, S, tab, sc)
        col, wk = kf[2].labels(fs[xs[0]].hw), kf[1].labels(fs[xs[0]].hw)
        classes.append({"colour": list(col), "weak": wk[0], "y": str(key[1]),
                        "fractional": E.fractional(fs[xs[0]], kf, 2, 1),
                        "self_conjugate": sc, "n": len(xs), "nbar": len(xbs),
                        "edges": [[r, c, m] for (r, c), m in sorted(ed.items())]})
        print(key[1], len(xs), len(xbs), len(ed), round(time.time() - t0), flush=True)
    Path(sys.argv[1]).write_text(json.dumps(
        {"weights": rec["weights"], "u1": [[str(x) for x in f.u1] for f in S],
         "an": [str(x) for x in d["an"]], "classes": classes}, indent=0))


if __name__ == "__main__":
    main()
