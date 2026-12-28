# ruff: noqa: E501, E731, E741
r"""Which rays of the parent of M1 survive the exchange, with the signs of sigma read from the stored spectrum of M1 (task origin-12, step 3).

A pair of fields exchanged by S always leaves one invariant combination.  A field that S maps to itself survives only if its sign is +1; the sign is read from the
massless spectrum of M1 (data/a2cubed_551D40AD725A_fields.json): number of fields of the even sectors with the same projected left charge and the same H-momentum.
The comparison also fixes the discrete torsion of the parent and is a check of it: 0 <= (stored - pairs) <= fixed for every charge.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""
import json
from collections import Counter, defaultdict

import numpy as np
from origin12_parent import DATA, cycles, fields, m1, triangles, verdict

NAME = "551D40AD725A"
key = lambda q, r: (tuple(np.round(q * 2592).astype(int).tolist()), tuple(int(x) for x in r))


def stored():
    import a2cubed_lattices as al

    m = next(m for m in json.loads((DATA / "a2cubed_wide.json").read_text())["models"] if m["key"] == NAME)
    lat = list(al.cases().values())[int(m["case"])]
    d = json.loads((DATA / f"a2cubed_{NAME}_fields.json").read_text())["fields"]
    even = [f for f in d if f["n"][0] % 2 == 0]
    return Counter(key(lat.euclid(np.array(f["charge"]) / 432), f["r"]) for f in even), len(d) - len(even)


def root_signs(roots, S):
    """(roots of the parent fixed by the exchange, sign of sigma on each): + if and only if the root is a gauge boson of M1."""
    import a2cubed_lattices as al

    m = next(m for m in json.loads((DATA / "a2cubed_wide.json").read_text())["models"] if m["key"] == NAME)
    lat = list(al.cases().values())[int(m["case"])]
    d = json.loads((DATA / f"a2cubed_{NAME}_fields.json").read_text())["roots"]
    have = {key(lat.euclid(np.array(x) / 432), ()) for x in d}
    fix = [x for x in roots if np.abs(x @ S[:22, :22] - x).max() < 1e-5]
    moved = {key((x + x @ S[:22, :22]) / 2, ()) for x in roots if np.abs(x @ S[:22, :22] - x).max() > 1e-5}
    on = [key(x, ()) in have for x in fix]
    assert len(have) == sum(on) + len(moved), (len(have), sum(on), len(moved))  # the even gauge bosons of M1, all of them
    return np.array(fix), on


def compare(P, R, lab, image, S, want, sign, swap):
    """Fields of the parent grouped by (projected charge, H-momentum) against the stored numbers."""
    Q = sign * (P + P @ S[:22, :22]) / 2
    group = defaultdict(list)
    for i, t in enumerate(lab):
        r = [2 * sum(1 for x in t if x // 3 == j) for j in range(3)]
        group[key(Q[i], [r[1], r[0], r[2]] if swap else r)].append(i)
    bad, status, open_ = 0, {}, 0
    for k in set(group) | set(want):
        g = group.get(k, [])
        fixed = [i for i in g if image[i] == i]
        pairs = sum(1 for i in g if image[i] > i and int(image[i]) in g)
        n = want.get(k, 0) - pairs
        bad += max(0, -n) + max(0, n - len(fixed))
        for i in g:
            status[i] = True if image[i] != i or n == len(fixed) else False if n <= 0 else None
        open_ += len(fixed) if 0 < n < len(fixed) else 0
    return bad, status, open_


def main():
    want, odd = stored()
    print("stored M1: even sectors", sum(want.values()), "odd sectors", odd)
    for kappa in range(3):
        b, S = m1(kappa)
        _, P, R, lab, image, _ = fields(b, S)
        for sign in (1, -1):
            for swap in (False, True):
                bad, st, op = compare(P, R, lab, image, S, want, sign, swap)
                if bad:
                    print("torsion", kappa, sign, swap, "mismatch", bad)
                    continue
                n = Counter(st.values())
                print("torsion", kappa, sign, swap, "EXACT", "pairs or +1", n[True], "sign -1", n[False], "undecided", op)
                for nm, rays in (("triangles", triangles(P, lab)), ("cycles", cycles(P, R))):
                    for v, cs in verdict(rays, P, R, image).items():
                        out = Counter("survives" if all(st[i] for i in c) else "sign undecided" if all(st[i] is not False for i in c) else "projected out" for c in cs)
                        print("  ", nm, v, dict(out))
                        ok = [c for c in cs if all(st[i] for i in c)]
                        if ok and "clash" not in v:
                            com = [(a, c) for i, a in enumerate(ok) for c in ok[i + 1:] if np.abs(P[list(a)] @ P[list(c)].T).max() < 1e-5 and np.abs(R[list(a)] @ R[list(c)].T).max() < 1e-5]
                            print("       letters", Counter(tuple(sorted(set().union(*[lab[i] for i in c]))) for c in ok), "commuting pairs", len(com))


if __name__ == "__main__":
    main()
