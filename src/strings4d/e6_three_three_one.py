"""Full-spectrum reading of the E6 transposition witness (R6000-R6004).

Input: the resolved charges of the Z6-II transposition model on N(E6^4) (Opus B R5029-R5031,
dot's toral resolution of issue #798), exported to
``agents/opus-5.5-high/data/e6_transposition_charges.json`` by
``agents/opus-5.5-high/scripts/e6_transposition_export.py``. Nothing here recomputes the string
spectrum: this module is exact rational arithmetic on that table.

The gauge algebra is su(3)_2^3 + u(1)^8. The left-handed chiral multiplets are

* theta^3:  T = (3,3,3), one adjoint of each factor, 8 singlets;
* theta^1:  9 antitriplets of each factor;
* theta^0:  plane 1: T and 3 singlets; plane 2: the conjugate of T and 9 singlets;
            plane 3: one adjoint of each factor and 2 neutral singlets.

A hypercharge witness is ``(c, w, y)``: factor ``c`` is colour, the weak SU(2) is the regular
SU(2) of factor ``w`` with Y_w = diag(1, 1, -2)/6 on its triplet, and ``y`` is the abelian part,
paired with an abelian charge ``q`` by the plain dot product. The third factor ``f`` is a gauged
family symmetry: it does not enter Y.
"""

from __future__ import annotations

import json
from collections import Counter
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path

DATA = (Path(__file__).resolve().parents[2]
        / "agents/opus-5.5-high/data/e6_transposition_charges.json")

ZERO = (Fr(0),) * 12
#: bosonic H-momenta (internal part) of the chiral multiplets, by sector / untwisted plane
R_THETA1 = (Fr(-1, 6), Fr(-1, 3), Fr(-1, 2))
R_THETA3 = (Fr(-1, 2), Fr(0), Fr(-1, 2))
R_PLANE = {1: (Fr(-1), Fr(0), Fr(0)), 2: (Fr(0), Fr(-1), Fr(0)), 3: (Fr(0), Fr(0), Fr(-1))}


def _vec(v) -> tuple:
    return tuple(Fr(x) for x in v)


def load(path: Path | str = DATA) -> dict:
    """{shift key: table} with every charge as a tuple of Fractions."""
    raw = json.loads(Path(path).read_text())["shifts"]
    out = {}
    for key, d in raw.items():
        out[key] = {
            "gram": [_vec(r) for r in d["gram"]],
            "antitriplets": [[_vec(q) for q in lab] for lab in d["antitriplets"]],
            "theta3_T": _vec(d["theta3_T"]),
            "theta3_adjoints": [_vec(q) for q in d["theta3_adjoints"]],
            "theta3_singlets": [_vec(q) for q in d["theta3_singlets"]],
            "untwisted_singlets": {int(k): [_vec(q) for q in v]
                                   for k, v in d["untwisted_singlets"].items()},
            "census": d["census"],
            "ky_counts": {Fr(k): n for k, n in d["ky_counts"].items()},
            "witnesses": [(c, w, _vec(y)) for c, w, y in d["witnesses"]],
        }
    return out


def dot(q, y) -> Fr:
    return sum((a * b for a, b in zip(q, y, strict=True)), Fr(0))


def add(*vs) -> tuple:
    return tuple(sum(x, Fr(0)) for x in zip(*vs, strict=True))


# ------------------------------------------------------------------ multiplets

def multiplets(t: dict) -> list[tuple[str, tuple[int, int, int], tuple]]:
    """Every left-handed chiral multiplet as (sector, (a, b, c), abelian charge).

    (a, b, c) are the representations under the three su(3): 1 singlet, 3 triplet, -3
    antitriplet, 8 adjoint. Gauginos are left out (they are real).
    """
    out = [("theta3", (3, 3, 3), t["theta3_T"])]
    for i, q in enumerate(t["theta3_adjoints"]):
        out.append(("theta3", tuple(8 if j == i else 1 for j in range(3)), q))
    out += [("theta3", (1, 1, 1), q) for q in t["theta3_singlets"]]
    for i, lab in enumerate(t["antitriplets"]):
        out += [("theta1", tuple(-3 if j == i else 1 for j in range(3)), q) for q in lab]
    out += [("plane1", (3, 3, 3), ZERO), ("plane2", (-3, -3, -3), ZERO)]
    out += [("plane3", tuple(8 if j == i else 1 for j in range(3)), ZERO) for i in range(3)]
    out += [("plane3", (1, 1, 1), ZERO)] * 2
    for k, qs in t["untwisted_singlets"].items():
        out += [(f"plane{k}", (1, 1, 1), q) for q in qs]
    return out


def census_ok(t: dict) -> bool:
    """The multiplet table accounts for every left-handed massless fermion of the export."""
    c = t["census"]
    dims = Counter()
    for sector, rep, _ in multiplets(t):
        dims[sector] += abs(rep[0] * rep[1] * rep[2])
    return (c["fermions_by_sector"] == {"0": 124, "1": 81, "2": 0, "3": 59, "4": 0, "5": 0}
            and dims["theta3"] == 59 and dims["theta1"] == 81
            and dims["plane1"] + dims["plane2"] + dims["plane3"] + 32 == 124
            and [sum(v) for v in c["untwisted"].values()] == [32, 30, 36, 26]
            and c["theta3_T_equals_plane"] == [1] and c["plane1_weights_are_minus_plane2"]
            and c["plane3_weights_are_roots"])


# ------------------------------------------------------------------ Standard Model content

_SIGN = {3: 1, -3: -1}


def _weak_parts(rep: int) -> list[tuple[int, Fr]]:
    """(SU(2) dimension, Y_w) of the pieces of a representation of the weak su(3)."""
    if rep == 1:
        return [(1, Fr(0))]
    if abs(rep) == 3:
        s = _SIGN[rep]
        return [(2, s * Fr(1, 6)), (1, -s * Fr(1, 3))]
    return [(3, Fr(0)), (1, Fr(0)), (2, Fr(1, 2)), (2, Fr(-1, 2))]


def sm_content(t: dict, witness) -> Counter:
    """Counter {(colour rep, SU(2) dim, Y): number of left-handed chiral multiplets}.

    Colour rep is 1, 3, -3 or 8. The family su(3) only multiplies (it does not enter Y).
    """
    c, w, y = witness
    f = 3 - c - w
    out = Counter()
    for _, rep, q in multiplets(t):
        for d2, yw in _weak_parts(rep[w]):
            out[(rep[c], d2, dot(q, y) + yw)] += abs(rep[f])
    return out


def conj(key):
    col, d2, yy = key
    return (-col if abs(col) == 3 else col, d2, -yy)


def chiral_index(content: Counter) -> dict:
    """Net number of each complex Standard Model representation (one of each conjugate pair)."""
    out = {}
    for key, n in content.items():
        net = n - content[conj(key)]
        if net > 0:
            out[key] = net
    return out


ONE_FAMILY = {(3, 2, Fr(1, 6)): 1, (-3, 1, Fr(-2, 3)): 1, (-3, 1, Fr(1, 3)): 1,
              (1, 2, Fr(-1, 2)): 1, (1, 1, Fr(1)): 1}


def electric_charges(content: Counter) -> Counter:
    """Counter {(colour rep, Q)} over SU(2) components, Q = T_3 + Y."""
    out = Counter()
    for (col, d2, yy), n in content.items():
        for k in range(d2):
            out[(col, yy + Fr(d2 - 1, 2) - k)] += n
    return out


def charges_integral(content: Counter) -> bool:
    """Colourless states have integer Q; triplets Q = 2/3 mod 1; antitriplets Q = 1/3 mod 1."""
    tri = {1: 0, 8: 0, 3: 1, -3: 2}
    return all((q + Fr(tri[col], 3)).denominator == 1 for col, q in electric_charges(content))


def sm_anomalies(content: Counter) -> dict:
    """The Standard Model anomaly coefficients summed over the FULL massless spectrum."""
    a3 = {1: 0, 8: 0, 3: 1, -3: -1}
    t3 = {1: Fr(0), 3: Fr(1, 2), -3: Fr(1, 2), 8: Fr(3)}
    dim3 = {1: 1, 3: 3, -3: 3, 8: 8}
    t2 = {1: Fr(0), 2: Fr(1, 2), 3: Fr(2)}
    out = Counter()
    for (col, d2, yy), n in content.items():
        out["SU(3)^3"] += n * a3[col] * d2
        out["SU(3)^2 Y"] += n * t3[col] * d2 * yy
        out["SU(2)^2 Y"] += n * t2[d2] * dim3[col] * yy
        out["grav^2 Y"] += n * dim3[col] * d2 * yy
        out["Y^3"] += n * dim3[col] * d2 * yy**3
        out["doublets"] += n * dim3[col] * (d2 == 2)
    return dict(out)


def gauge_anomalies(t: dict) -> dict:
    """Anomalies of the full gauge algebra su(3)^3 + u(1)^12 (lattice Cartan directions).

    Returns the cubic su(3) index of each factor, the mixed u(1)-su(3)^2 vectors, the
    gravitational vector and the number of nonzero entries of the cubic abelian tensor.
    """
    a3 = {1: 0, 8: 0, 3: 1, -3: -1}
    tt = {1: Fr(0), 3: Fr(1, 2), -3: Fr(1, 2), 8: Fr(3)}
    cubic3 = [0, 0, 0]
    mixed = [ZERO, ZERO, ZERO]
    grav = ZERO
    cub = Counter()
    for _, rep, q in multiplets(t):
        dim = abs(rep[0] * rep[1] * rep[2])
        for i in range(3):
            others = dim // abs(rep[i])
            cubic3[i] += a3[rep[i]] * others
            mixed[i] = add(mixed[i], tuple(tt[rep[i]] * others * x for x in q))
        grav = add(grav, tuple(dim * x for x in q))
        nz = [i for i, x in enumerate(q) if x]
        for i, j, k in product(nz, repeat=3):
            if i <= j <= k:
                cub[(i, j, k)] += dim * q[i] * q[j] * q[k]
    return {"cubic": cubic3, "mixed": mixed, "grav": grav,
            "abelian_cubic_nonzero": sum(1 for v in cub.values() if v)}


def k_y(t: dict, witness) -> Fr:
    """k_Y = 2 |y|^2 + 2/3 (abelian part in the lattice Gram, weak part of su(3)_2)."""
    y = witness[2]
    norm = sum((y[i] * t["gram"][i][j] * y[j] for i in range(12) for j in range(12)), Fr(0))
    return 2 * norm + Fr(2, 3)


# ------------------------------------------------------------------ couplings

def h_momentum_ok(rs) -> bool:
    """Exact H-momentum conservation of a tree-level superpotential term.

    ``rs`` are the internal bosonic H-momenta of the n fields. Two fermion vertices sit in the
    -1/2 picture, one boson in the -1 picture and n - 3 bosons in the 0 picture, each of which
    moves one plane by +-1. So sum(r) + (1, 1, 1) must be a sum of n - 3 signed unit vectors.
    """
    tot = [sum(r[i] for r in rs) + 1 for i in range(3)]
    if any(x.denominator != 1 for x in tot):
        return False
    steps = sum(abs(x) for x in tot)
    n = len(rs) - 3
    return steps <= n and (n - steps) % 2 == 0


def neutral_triples(t: dict, c: int, w: int) -> list[tuple[int, int, int]]:
    """(i, j, k): antitriplets C_i, W_j, F_k whose abelian charges add up to zero.

    With the neutral trifundamental of theta^3 they make the only gauge-invariant quartic term
    T.C.W.F allowed by the point group (3 + 1 + 1 + 1 = 6).
    """
    f = 3 - c - w
    a = t["antitriplets"]
    return [(i, j, k) for i in range(9) for j in range(9) for k in range(9)
            if add(a[c][i], a[w][j], a[f][k]) == ZERO]


def blocks(triples) -> list[tuple[frozenset, frozenset, frozenset]]:
    """Connected blocks of the triples: (C indices, W indices, F indices) of each block."""
    todo = set(triples)
    out = []
    while todo:
        comp = {todo.pop()}
        grew = True
        while grew:
            more = {x for x in todo if any(x[s] == z[s] for z in comp for s in range(3))}
            grew = bool(more)
            comp |= more
            todo -= more
        out.append(tuple(frozenset(x[s] for x in comp) for s in range(3)))
    return sorted(out, key=lambda b: sorted(b[0]))


def is_latin_block(triples, block) -> bool:
    """Six triples on 3 + 3 + 3 fields; relabelled, (i, j, k) is allowed iff i, j, k differ."""
    cs, ws, fs = (sorted(s) for s in block)
    tr = [x for x in triples if x[0] in cs]
    if len(tr) != 6 or len(cs) != 3 or len(ws) != 3 or len(fs) != 3:
        return False
    # the W never paired with C_i and the F never paired with C_i give the relabelling
    wmap, fmap = {}, {}
    for n, i in enumerate(cs):
        w_free = [j for j in ws if all(x[:2] != (i, j) for x in tr)]
        f_free = [k for k in fs if all((x[0], x[2]) != (i, k) for x in tr)]
        if len(w_free) != 1 or len(f_free) != 1:
            return False
        wmap[w_free[0]], fmap[f_free[0]] = n, n
    got = {(cs.index(i), wmap[j], fmap[k]) for i, j, k in tr}
    return got == {(i, j, k) for i in range(3) for j in range(3) for k in range(3)
                   if len({i, j, k}) == 3}


def yukawa_rank(n_higgs: int, n_flavons: int = 3) -> int:
    """Rank of M[f][i] = sum over allowed (i, j, k) of lam_ijk h_j phi_k[f] for generic values
    (texture: i, j, k all different). Only the first ``n_higgs`` doublets h_j and the LAST
    ``n_flavons`` family vectors phi_k are switched on (so one of each never share a label)."""
    import sympy as sp
    primes = iter(sp.primerange(2, 400))
    lam = {(i, j, k): next(primes) for i in range(3) for j in range(3) for k in range(3)
           if len({i, j, k}) == 3}
    h = [next(primes) if j < n_higgs else 0 for j in range(3)]
    phi = [[next(primes) if k >= 3 - n_flavons else 0 for _ in range(3)] for k in range(3)]
    m = sp.Matrix(3, 3, lambda f, i: sum(v * h[j] * phi[k][f]
                                         for (a, j, k), v in lam.items() if a == i))
    return m.rank()


def lepton_triples(t: dict, w: int) -> dict[tuple, list[tuple[int, int, int]]]:
    """{theta^3 singlet charge: [(a, b, c)]}: three different weak antitriplets and one theta^3
    singlet with total abelian charge zero (the term eps W_a W_b W_c S, point group 1+1+1+3)."""
    a = t["antitriplets"][w]
    out = {}
    for s in sorted(set(t["theta3_singlets"])):
        tr = [(i, j, k) for i in range(9) for j in range(i + 1, 9) for k in range(j + 1, 9)
              if add(a[i], a[j], a[k], s) == ZERO]
        if tr:
            out[s] = tr
    return out


# ------------------------------------------------------------------ purely right-moving symmetries

SYMMETRY_DATA = DATA.with_name("e6_right_symmetry_phases.json")


def load_symmetry(path: Path | str = SYMMETRY_DATA) -> dict:
    """Bilinear forms on I*/I (R6005) and the shift h of each model, as Fractions."""
    d = json.loads(Path(path).read_text())
    d["bilinear"] = {k: [_vec(r) for r in b] for k, b in d["bilinear"].items()}
    for v in d["shifts"].values():
        v["h"] = _vec(v["h"])
    return d


def quadratic(b, n) -> Fr:
    """A quadratic refinement of the bilinear form b at the integer vector n, mod 1. Two
    refinements differ by a linear character, which cancels when the total charge is fixed."""
    r = range(len(n))
    tot = sum((n[i] * n[j] * b[i][j] for i in r for j in r if i < j), Fr(0))
    return (tot + sum((n[i] * (n[i] - 1) / 2 * b[i][i] for i in r), Fr(0))) % 1


def twisted_labels(t: dict, h) -> list[list[tuple]]:
    """Integer vectors q + v - h of the 27 antitriplets. v is a fixed visible weight per factor
    (coordinates 4..7), fixed here only mod integers: that also changes phases linearly."""
    out = []
    for lab in t["antitriplets"]:
        v = tuple((b - a) % 1 for a, b in zip(lab[0], h, strict=True))
        assert not any(v[:4]) and not any(v[8:])
        n = [tuple(x + y - z for x, y, z in zip(q, v, h, strict=True)) for q in lab]
        assert all(x.denominator == 1 for q in n for x in q)
        out.append(n)
    return out


def triple_phases(b, labels, c: int, w: int, triples) -> Counter:
    """Counter of the phase phi(C_i) phi(W_j) phi(F_k) (up to one common constant)."""
    f = 3 - c - w
    q = [[quadratic(b, n) for n in lab] for lab in labels]
    return Counter((q[c][i] + q[w][j] + q[f][k]) % 1 for i, j, k in triples)
