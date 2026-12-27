"""Order-2 shifts that commute with theta: in the seven transposition orbits all are gauge shifts.

A shift of order 2 is an operator e(p.v) on the Narain lattice Gamma with 2v in Gamma, v modulo
Gamma. It commutes with theta iff (1 - theta) v is in Gamma, that is, iff 2v is a fixed vector of
theta on Gamma/2Gamma. Gauge shifts are v = delta with 2 delta in I = {p : theta p = p}; as I is
primitive they fill a subspace of dimension rank I = 14 of (Gamma/2Gamma)^theta. If the dimension
of (Gamma/2Gamma)^theta is also 14, there is nothing else: gauge shift times half a period of the
plane-3 torus is always a pure gauge shift, and it acts trivially on the momenta with theta p = -p,
so on the neutral gravitino. The dimension is 28 - rank of theta - 1 over F_2: exact, no search.
In the parent of model 610 (e6_susy_boundary.py) the dimension is 16.

For the seven orbits the classes c in (1/2)I modulo I* (16 of them) are also compared one by one:
`theta_sector` lists the massless fermions of the theta sector with shift h + c.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/\
e6_order_two_shifts.py --cache DIR [--parent]
(15 min the first time, DIR/orbits7.pkl; then seconds. --parent needs DIR as in e6_region_610.py)
"""

import argparse
import itertools
import json
import pickle
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import e6_orbit_spectra as es
import e6_orbit_toral as et
import numpy as np
import sympy as sp
from verify_610_hamiltonian import short

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25


def rank2(m):
    """Rank over F_2 of an integer matrix."""
    rows, r = [int("".join(str(int(x) % 2) for x in v), 2) for v in m], 0
    while rows:
        p = rows.pop()
        if p:
            r += 1
            low = p & -p
            rows = [x ^ p if x & low else x for x in rows]
    return r


def fixed_dimension(action):
    """Dimension of the fixed vectors of theta on Gamma/2Gamma."""
    return len(action) - rank2(np.array(action) - np.eye(len(action), dtype=int))


def orbits(cache):
    path = Path(cache) / "orbits7.pkl"
    if path.exists():
        return pickle.loads(path.read_bytes())
    out = []
    for rec in json.loads(es.DATA.read_text()):
        m = es.model(rec)
        a, (rest, shift, left) = next(iter(f25.chiral_shifts(m).values())), et.toralise(m)
        old = f25.orbifold(m, a, "Z6-II")
        new = fa.Orbifold(6, old.gram_l, old.gram_r, rest, [0] * 28, left, old.phiR, old.v)
        new.h = [Fr(int(x.p), int(x.q)) for x in sp.Matrix([old.h]) + shift]
        out.append(new)
        print("orbit", len(out) - 1, "built", flush=True)
    path.write_bytes(pickle.dumps(out))
    return out


def classes(orb):
    """{consistent with level matching: [2c]} for the non-trivial c in (1/2) I modulo I*."""
    g, seen = np.array(orb.I.G.tolist(), int), {}
    for x in itertools.product((0, 1), repeat=orb.I.r):
        k = tuple(np.array(x) @ g % 2)
        if k not in seen or sum(x) < sum(seen[k]):
            seen[k] = x
    h, out = [Fr(x) for x in orb.I.coords(orb.h)], {True: [], False: []}
    for k, x in seen.items():
        if any(k):
            y = [2 * a + Fr(b, 2) for a, b in zip(h, x, strict=True)]
            norm = sum(y[i] * int(g[i, j]) * x[j] for i in range(len(g)) for j in range(len(g)))
            out[(3 * norm / 2).denominator == 1].append(x)      # 3 ((h + c)^2 - h^2)
    return out


def theta_sector(orb, h):
    """{6 x charges: number} of the massless fermions of the theta sector (all of one helicity)."""
    gi = np.linalg.inv(np.array(orb.I.G.tolist(), float))
    assert all(x == Fr(1, 2) for x in orb.phiL) and len(orb.phiL) == 4
    ev = np.linalg.eigvals(np.array(orb.A.tolist(), float))
    deg = np.sqrt(np.prod([abs(1 - x) for x in ev if abs(1 - x) > 1e-6]) * np.linalg.det(gi))
    q = short(gi, (h @ np.linalg.inv(gi)) % 1, 1.)
    level = .5 - np.einsum("ni,ij,nj->n", q, gi, q) / 2         # vacuum energy -1 + 4/8
    out = Counter()
    for v, x in zip(q, level, strict=True):
        n = 1 if abs(x) < 1e-6 else 8 if abs(x - .5) < 1e-6 else 0
        if n:
            out[tuple(np.round(6 * v).astype(int).tolist())] += n * round(deg)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True)
    ap.add_argument("--parent", action="store_true")
    args = ap.parse_args()
    for i, orb in enumerate(orbits(args.cache)):
        act, kind = np.array(orb.A.tolist(), int), classes(orb)
        h = np.array([float(x) for x in orb.I.coords(orb.h)])
        size = {k: sorted({sum(theta_sector(orb, h + np.array(x) / 2).values()) for x in v})
                for k, v in kind.items()}
        print(f"orbit {i}: rank I = {orb.I.r}, dimension of (Gamma/2Gamma)^theta = "
              f"{fixed_dimension(act)}; c in (1/2)I/I*: {len(kind[True])} level matched, "
              f"{len(kind[False])} not; fermions of the theta sector: "
              f"{sum(theta_sector(orb, h).values())} with h, {size[True]} and {size[False]} "
              "with h + c", flush=True)
    if args.parent:
        import e6_susy_boundary as sb
        import e6_vacuum_moduli as vm
        par = sb.Parent(vm.potential(610, args.cache), args.cache)
        print("parent of 610: rank I = 14, dimension of (Gamma'/2Gamma')^theta =",
              fixed_dimension(np.array(par.action.tolist(), int)))
        twice = 2 * par.n
        print("model 610 is orbit 5 divided by (-1)^F e(p.n), 2n a null vector of N:",
              sb.whole(twice), twice * par.orb.A == -twice, sb.whole(par.n - par.delta))


if __name__ == "__main__":
    main()
