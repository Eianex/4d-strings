# ruff: noqa: E501
"""F = 0, necessary condition, for published sets of vevs of content 27 (triality-old): the terms of W that are on in the F equation of every invariant neutral field.

An F equation with exactly one term on cannot be cancelled. The fields that are off count too (their equation is linear in them). All selection rules, W up to degree DEG,
multiplets with several components: the hidden tensor decides which component gets the term.
Run: python FILE DEG SETS.json [names of the sets, by number]
"""

import json
import sys

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_vacuum as pv
import numpy as np
import protected_two_all_on as ao
import protected_two_fzero as fz  # noqa: F401  (deeper tables in pv.Vacuum)
import triality_old_classes as tc


def equations(m, on, deg):
    """{invariant field: [(degree of the term of W, vevs of the term)]} for the components `on` (indices of g.comp)."""
    g, f = m.g, m.f
    v = pv.Vacuum(f, g, [g.s.index(i) for i in on], np.ones(len(on)), deg - 1)
    ao.deeper(v.st, deg - 1)
    out = {}
    for i in m.vev:
        a, h = g.comp[i]
        q = f.mult[a]["high"][h]
        out[i] = [(len(z) + 1, z) for z in v.st.monomials((a,), -q, deg - 1, 2) if v.term((a,), (h,), z, [q])]
    return out


def main(deg, path, *which):
    tc.watch()
    deg, d = int(deg), json.load(open(path, encoding="utf8"))
    m = co.Model(int(d["content"]))
    at = {tuple(c): j for j, c in enumerate(m.g.comp)}
    for n, s in enumerate(d["sets"]):
        if which and str(n) not in which:
            continue
        on = [at[tuple(c)] for c in s["set"]]
        m.symmetry(pv.kept(m.g, [m.g.s.index(i) for i in on]))
        eq = equations(m, on, deg)
        print("==", n, s["name"], "|", len(on), "on of", len(m.vev), "invariant, group", m.mod)
        for k in range(3, deg + 1):
            c = {i: sum(j <= k for j, _ in t) for i, t in eq.items()}
            one = [m.name(i) + ("" if i in on else " (off)") for i, z in c.items() if z == 1]
            print("  W to degree", k, "| equations with terms", sum(z > 0 for z in c.values()), "of", len(c), "| with a single term", len(one), one, flush=True)
        low = {m.name(i): [(j, [m.name(on[x]) for x in z]) for j, z in t if j == min(q for q, _ in t)][:2] for i, t in eq.items() if t}
        print("  lowest terms", low)
        print("  ", round(cm.memory()), "MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
