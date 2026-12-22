"""The eight chiral shifts of orbit 5: one table of charges and one theory (follows R6024).

1. Tables. The twist is made toral once (e6_orbit_toral.toralise) and `spectrum` runs for each
   shift. It checks the original charges sector by sector, N = 1 and the U(1)^14 anomalies.
2. Isometry. Points: all the weights q of the massless states in the full Cartan R^14 (roots
   included). Label of q: the number of states for every (sector g^k, helicity, right H-momenta).
   `isometry` looks for a linear map of R^14 that preserves the scalar product and sends labelled
   points to labelled points. It sends a basis of R^14 made of weights to all the possible images
   (complete search, pruned with exact invariants) and then checks every point of the list. Roots
   go to roots, so the map contains the permutation of the SU(3) factors and the conjugations.
   Control: with the sectors k and 6 - k exchanged there must be no map.
   This compares massless states only, not couplings or massive levels.
3. Lattice. An automorphism c of the Narain lattice Gamma that commutes with the twist g, and with
   the right supercurrent, sends the orbifold with shift h to the one with shift h c. Shifts that
   differ by I* (projection of Gamma on the fixed space I) are the same orbifold up to conjugation.
   `lattice_maps` takes c = -1 on Gamma and all the c in W(E6) of block 1, and of the exchanged
   blocks 2 and 3, that commute with g. These act as the identity on the right. If they join all
   the shifts, the eight orbifolds are the same conformal field theory.
   Lift: the lift of g acts trivially on I, and c maps I to I, so the conjugate lift does too; two
   such lifts differ by a translation orthogonal to I, which is a conjugation.
With --search, em.analyse also runs on every table that is not the first one (not needed when 2
gives an isometry). --cache DIR keeps the eight spectra (about 20 minutes to compute) in DIR.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_orbit5_shifts.py [--cache DIR] [--search]
"""

import argparse
import json
import pickle
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import e6_orbit_embeddings as em
import e6_orbit_spectra as es
import e6_orbit_toral as et
import numpy as np
import sympy as sp

from strings4d import front_b25 as f25
from strings4d import z6ii_chirality as zc

ORBIT = 5


def spectra(m, shifts, cache):
    """[(spectrum in the full Cartan, inverse Gram matrix)] of every shift."""
    out, toral = [], None
    for i, a in enumerate(shifts.values()):
        path = cache / f"orbit{ORBIT}_shift{i}.pkl" if cache else None
        if path and path.exists():
            got = pickle.loads(path.read_bytes())
            assert got[0] == a
        else:
            toral = toral or et.toralise(m)
            spec, gi = et.spectrum(m, toral, a)
            got = a, {k: dict(v) for k, v in spec.items()}, gi
            if path:
                path.write_bytes(pickle.dumps(got))
        out.append(got[1:])
    return out


def points(spec, gi, exchange=False):
    """(integer weights, their integer scalar products, labels). Common scales: 3 and det."""
    den = int(sp.ilcm(*[x.q for x in gi]))
    g = np.array((gi * den).tolist(), dtype=np.int64)
    out = defaultdict(Counter)
    for k, v in spec.items():
        for (q, r, _), n in v.items():
            x = [3 * Fr(t) for t in q]
            assert all(t.denominator == 1 for t in x)
            out[tuple(map(int, x))][-k % 6 if exchange else k, r] += n
    x = np.array(list(out), dtype=np.int64)
    return x, x @ g @ x.T, [tuple(sorted(c.items())) for c in out.values()]


def colours(*sets):
    """Refined colours of the points: label, then the scalar products with every colour."""
    cols, n = [p[2] for p in sets], 0
    while True:
        ids = {}
        cols = [np.array([ids.setdefault(c, len(ids)) for c in cc]) for cc in cols]
        if len(ids) == n:
            return cols
        n = len(ids)
        cols = [[(int(c[i]), tuple(sorted(Counter(zip(c.tolist(), row, strict=True)).items())))
                 for i, row in enumerate(p[1].tolist())] for c, p in zip(cols, sets, strict=True)]


def isometry(a, b):
    """Rational matrix M with x -> x M from the labelled points a onto b, or None (complete)."""
    ca, cb = colours(a, b)
    size = Counter(ca.tolist())
    if size != Counter(cb.tolist()):
        return None
    base = []
    for i in sorted(range(len(ca)), key=lambda i: (size[ca[i]], i)):
        if sp.Matrix(a[0][[*base, i]].tolist()).rank() > len(base):
            base.append(i)
        if len(base) == a[0].shape[1]:
            break
    assert len(base) == a[0].shape[1]                        # the weights span the whole Cartan
    inv = sp.Matrix(a[0][base].tolist()).inv()
    den = int(sp.ilcm(*[x.q for x in inv]))
    inv = np.array((inv * den).tolist(), dtype=object)
    target = {tuple(x): t for x, t in zip(b[0].tolist(), b[2], strict=True)}

    def profile(p, c, chosen):
        return np.unique(np.column_stack([c, p[1][:, chosen]]), axis=0, return_counts=True)

    want = [profile(a, ca, base[:k]) for k in range(len(base) + 1)]

    def go(im):
        k = len(im)
        if not all(np.array_equal(x, y) for x, y in zip(profile(b, cb, im), want[k], strict=True)):
            return None
        if k == len(base):
            num = inv @ b[0][im].astype(object)
            y = a[0].astype(object) @ num
            if any(t % den for t in y.ravel()):
                return None
            image = {tuple(int(t) // den for t in r): s for r, s in zip(y, a[2], strict=True)}
            return sp.Matrix(num.tolist()) / den if image == target else None
        ok = cb == ca[base[k]]
        for j, t in enumerate(im):
            ok &= b[1][:, t] == a[1][base[j], base[k]]
        for t in np.flatnonzero(ok):
            got = go([*im, int(t)])
            if got is not None:
                return got
        return None

    return go([])


def factor_map(mat, a, b, gi):
    """For each simple factor of a (order of its table): position of its image in the table b."""
    fa_, fb = et.simple_roots(a, gi), et.simple_roots(b, gi)
    out = []
    for roots, level in fa_:
        x = sp.Matrix([roots[0]]) * mat * gi
        hit = [j for j, (s, k) in enumerate(fb)
               if k == level and any((x * sp.Matrix([r]).T)[0] for r in s)]
        assert len(hit) == 1
        out.append(hit[0])
    return out


def weyl_e6(form):
    one = np.eye(6, dtype=int)
    gens = [one - np.outer(form[:, i], one[i]) for i in range(6)]
    seen, new = {one.tobytes(): one}, [one]
    while new:
        old, new = new, []
        for y in (x @ s for x in old for s in gens):
            if y.tobytes() not in seen:
                seen[y.tobytes()] = y
                new.append(y)
    assert len(seen) == 51840
    return np.array(list(seen.values()))


def lattice_maps(m, shifts):
    """{permutation of the shift cosets: where it comes from}, each checked to preserve Gamma."""
    keys, el = list(shifts), np.array(m.element.tolist(), dtype=int)
    group = weyl_e6(np.array(m.form[:6, :6].tolist(), dtype=int))
    basis, _ = zc.invariant_basis(m, 1)
    inv, out = m.gram.inv(), {}

    def add(c, name):
        assert c * m.action(1) == m.action(1) * c and c * m.form * c.T == m.form
        assert all(x.is_integer for x in m.coords * c * m.form * m.coords.T * inv)
        images = [sp.Matrix([a]) * basis / 6 * c * m.form * basis.T for a in shifts.values()]
        out.setdefault(tuple(keys.index(tuple(x % 1 for x in h)) for h in images), name)

    add(-sp.eye(30), "-1")
    b1, b23, b32 = el[6:12, 6:12], el[12:18, 18:24], el[18:24, 12:18]
    back = np.array(sp.Matrix(b23.tolist()).inv().tolist(), dtype=int)
    for name, w in (("block 1", b1), ("blocks 2, 3", b23 @ b32)):
        seen = set()
        for x in group[((group @ w) == (w @ group)).all((1, 2))]:
            c = np.eye(24, dtype=int)
            if name == "block 1":
                c[6:12, 6:12] = x
            else:
                c[12:18, 12:18], c[18:24, 18:24] = x, back @ x @ b23
            c = sp.diag(sp.Matrix(c.tolist()), sp.eye(6))
            action = tuple(basis * c)
            if action not in seen:                           # only the action on I matters
                seen.add(action)
                add(c, name)
    return out


def orbits(perms, n):
    left, out = set(range(n)), []
    while left:
        orb = [min(left)]
        for i in orb:
            orb += sorted({p[i] for p in perms} - set(orb))
        out.append(sorted(orb))
        left -= set(orb)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", type=Path)
    ap.add_argument("--search", action="store_true")
    args = ap.parse_args()
    m = es.model(json.loads(es.DATA.read_text())[ORBIT])
    shifts = f25.chiral_shifts(m)
    perms = lattice_maps(m, shifts)
    for p, name in perms.items():
        print("lattice automorphism", name, "sends the shifts 0..7 to", p)
    print("classes of shifts under these automorphisms:", orbits(perms, len(shifts)), flush=True)

    specs = spectra(m, shifts, args.cache)
    first, gi = specs[0]
    ref = points(first, gi)
    assert et.table(first, gi) == json.loads(em.DATA.read_text())[f"orbit {ORBIT}, first shift"]
    print("weights", len(ref[0]), "control (sectors k and 6 - k exchanged) isometric:",
          isometry(ref, points(first, gi, exchange=True)) is not None)
    for i, (a, (spec, g)) in enumerate(zip(shifts.values(), specs, strict=True)):
        assert g == gi
        t, mat = et.table(spec, g), isometry(ref, points(spec, g))
        if mat is not None:
            assert mat * gi * mat.T == gi
        print(f"shift {i} {a}: levels {t['levels']}, left-handed states",
              sum(s[2] for s in t["states"]), "isometric to shift 0:", mat is not None,
              "| factors go to", mat is not None and factor_map(mat, first, spec, g), flush=True)
        if i and (args.search or mat is None):
            em.analyse(f"    shift {i}", t)


if __name__ == "__main__":
    main()
