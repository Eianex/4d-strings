"""R296-R297: the gauge groups and charged matter of the four heterotic Gepner vacua of R190.

R190 (``intrinsic_core_d6_gepner``) counted V and H for the no-F D = 6 vacua on the Gepner K3
points (4,4,4) and (1,10,10), orbifolded by J_g = (left gauge part, right 6A).  Here every massless
state is kept with its left labels, and the gauge algebra is read off:

* untwisted vectors: SO(12) currents, the three Gepner U(1) currents J_i, the hidden currents, the
  SO(12) spinor states (0,1,1)^3 and the spectral-flow states (0,+-2,2)^3.  66 + 1 + 32 + 32 + 2
  = 133 is E7 (SO(12) x SU(2) with (32, 2)); two Gepner U(1)s are left over (the Gepner-point
  enhancement, already present in the (2,2) model E8 x E7 x U(1)^2);
* twisted vectors (only model A on (4,4,4)): an SU(3) triplet in sector 1 and its conjugate in
  sector 5, charged under J_1 - J_2, which complete SU(3) x U(1) to SU(4); and one neutral
  current in sector 3, the weight-one primary (4,0,0) of the third k = 4 factor (an extra U(1)).

Representations: E7 level-one reps are 1 and 56, and the 56 contains 32 SO(12) spinor states, so
n_56 = (spinor-class hyper units)/32.  E6 27s and SU(3) triplets are read from the hidden class.
For SU(4) the J_1 - J_2 charge separates 4 = 1_{-1} + 3_{1/3} from 6 = 3_{-2/3} + 3bar_{2/3}
(normalisation fixed by the twisted root 3_{4/3}).

Anomalies: Kumar-Morrison-Taylor conditions with T = 1, lattice U (Gram [[0,1],[1,0]]),
a = (-2, -2).  Group-theory coefficients (tr_R F^2 = A_R tr F^2, tr_R F^4 = B_R tr F^4 +
C_R (tr F^2)^2) and lambda as in Kumar, Morrison, Taylor, arXiv:1008.1062, eqs. (6)-(12).
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as Fr
from functools import cache

from strings4d.intrinsic_core_d6_gepner import gepner_model

MODELS = [((4, 4, 4), "A"), ((4, 4, 4), "B"), ((1, 10, 10), "A"), ((1, 10, 10), "B")]


def hq(k: int, lab) -> tuple[Fr, Fr]:
    """(h, q) of the lowest state of the N = 2 minimal-model label (l, m, s) at level k."""
    l, m, s = lab  # noqa: E741
    K = k + 2
    out = set()
    for L, M, S in ((l, m, s), (k - l, m + K, s + 2)):
        for a in range(-3, 4):
            for b in range(-3, 4):
                mm, ss = M + 2 * K * a, S + 4 * b
                if abs(mm - ss) <= L and -2 <= ss <= 2:
                    out.add((Fr(L * (L + 2) - mm * mm, 4 * K) + Fr(ss * ss, 8),
                             Fr(mm, K) - Fr(ss, 2)))
    hmin = min(h for h, _ in out)
    low = {x for x in out if x[0] == hmin}
    assert len(low) == 1, (k, lab, out)
    return low.pop()


@cache
def records(levels, left):
    m = gepner_model(levels, left)
    m.spectrum(record=True)
    return m, tuple(m.records)


def vectors(levels, left) -> dict:
    """{(sector, left labels): number of vector multiplets}."""
    _, rec = records(levels, left)
    out: dict = defaultdict(int)
    for sec, kind, _r, lab, mult, _n0, n1 in rec:
        if kind == "V" and n1:
            out[(sec, lab)] += mult * n1
    return {k: Fr(v, 4) for k, v in out.items()}


def hypers(levels, left) -> list:
    """[(sector, left labels, hyper units)] from the hyper scalars (SO(4) class O)."""
    _, rec = records(levels, left)
    out: dict = defaultdict(int)
    for sec, kind, _r, lab, mult, _n0, n1 in rec:
        if kind == "O" and n1:
            out[(sec, lab)] += mult * n1
    return [(s, lab, Fr(v, 4)) for (s, lab), v in sorted(out.items())]


def _gepner_charges(levels, lab):
    return [hq(k, x) for k, x in zip(levels, lab[:3], strict=True)]


RANK = {"E7": 7, "E6": 6, "SU(3)": 2, "SU(4)": 3, "SO(16)": 8}


def gauge_algebra(levels, left) -> dict:
    """Simple factors {name: dim} (all at level one) and the number of U(1)s, from the vectors."""
    vec = vectors(levels, left)
    vac = ((0, 0, 0),) * 3
    hidden_dim = {"A": 78 + 8, "B": 120}[left]
    untw = sum(c for (s, _), c in vec.items() if s == 0)
    vac_count = sum(c for (s, lab), c in vec.items() if s == 0 and lab[:3] == vac
                    and lab[3] == (0, 0))
    assert vac_count == 66 + 3 + hidden_dim
    spin = sum(c for (s, lab), c in vec.items() if s == 0 and lab[3] in ((1, 0), (0, 1)))
    flow = untw - vac_count - spin
    assert (spin, flow) == (64, 2)  # E7 = SO(12) x SU(2) + (32, 2)
    fac = {"E7": 133}
    fac.update({"E6": 78, "SU(3)": 8} if left == "A" else {"SO(16)": 120})
    n_u1 = 2
    tw = {k: c for k, c in vec.items() if k[0] != 0}
    for (s, lab), c in tw.items():
        hid = lab[4:]
        ch = _gepner_charges(levels, lab)
        if hid != ((0,), (0,)):  # SU(3) (anti)triplet: roots of SU(4) if charged under J1 - J2
            assert c == 3 and ch[0][1] - ch[1][1] == (Fr(4, 3) if s == 1 else Fr(-4, 3))
        else:  # neutral current: an extra U(1)
            assert c == 1 and all(q == 0 for _, q in ch)
    if tw:
        triplets = sum(c for (s, lab), c in tw.items() if lab[4:] != ((0,), (0,)))
        assert triplets == 6
        del fac["SU(3)"]
        fac["SU(4)"] = 15
        n_u1 = 2 - 1 + sum(1 for (s, lab) in tw if lab[4:] == ((0,), (0,)))
    dim = sum(fac.values()) + n_u1
    assert dim == sum(vec.values())
    rank = sum(RANK[f] for f in fac) + n_u1
    return {"factors": fac, "u1": n_u1, "dim": dim, "rank": rank}


def matter(levels, left) -> dict:
    """Charged hypermultiplets {(factor, rep): number of full hypers} and neutral singlets."""
    hy = hypers(levels, left)
    tot = sum(c for *_, c in hy)
    out: dict = defaultdict(Fr)
    used = Fr(0)
    for _s, lab, c in hy:
        if lab[3] in ((1, 0), (0, 1)):  # SO(12) spinor: 32 states of each 56
            out[("E7", "56")] += c / 32
    used += out[("E7", "56")] * 56
    if left == "B":
        for _s, lab, c in hy:
            if lab[4] == (1, 1):
                out[("SO(16)", "16")] += c / 16
        used += out[("SO(16)", "16")] * 16
    else:
        su4 = "SU(4)" in gauge_algebra(levels, left)["factors"]
        for s, lab, c in hy:
            if lab[4] != (0,):
                out[("E6", "27")] += c / 27
            elif lab[5] != (0,):
                if not su4:
                    out[("SU(3)", "3")] += c / 3
                    continue
                ch = _gepner_charges(levels, lab)
                hw = sum(h for h, _ in ch) + Fr(1, 3)
                assert hw == 1  # lowest states: the charges are those of the primaries
                dq = (ch[0][1] - ch[1][1]) * (1 if lab[5] == (1,) else -1)  # charge of the 3
                if dq == Fr(1, 3):
                    out[("SU(4)", "4")] += c / 3
                elif dq == Fr(-2, 3):
                    out[("SU(4)", "6")] += c / 6
                else:
                    raise AssertionError((s, lab, dq))
        used += out[("E6", "27")] * 27
        if ("SU(3)", "3") in out:
            used += out[("SU(3)", "3")] * 3
        if ("SU(4)", "4") in out:
            used += out[("SU(4)", "4")] * 4 + out[("SU(4)", "6")] * 6
            # the SU(3)-singlet partners of the 4s: J1 - J2 = +-1 states in sectors 0 and 3
            part = Fr(0)
            for s, lab, c in hy:
                if s in (0, 3) and lab[3] == (0, 0) and lab[4:] == ((0,), (0,)):
                    ch = _gepner_charges(levels, lab)
                    if abs(ch[0][1] - ch[1][1]) == 1:
                        part += c
            assert part == out[("SU(4)", "4")]
    out["singlets"] = tot - used
    return {k: v for k, v in out.items() if v}


# ------------------------------------------------------------------ 6D anomaly factorization

LAMBDA = {"E7": 12, "E6": 6, "SU(3)": 1, "SU(4)": 1, "SO(16)": 2}
# (A, B, C): tr_R F^2 = A tr F^2, tr_R F^4 = B tr F^4 + C (tr F^2)^2
GT = {
    ("E7", "adj"): (3, 0, Fr(1, 6)), ("E7", "56"): (1, 0, Fr(1, 24)),
    ("E6", "adj"): (4, 0, Fr(1, 2)), ("E6", "27"): (1, 0, Fr(1, 12)),
    ("SU(3)", "adj"): (6, 0, 9), ("SU(3)", "3"): (1, 0, Fr(1, 2)),
    ("SU(4)", "adj"): (8, 8, 6), ("SU(4)", "4"): (1, 1, 0), ("SU(4)", "6"): (2, -4, 3),
    ("SO(16)", "adj"): (14, 8, 3), ("SO(16)", "16"): (1, 1, 0),
}


def anomaly(levels, left) -> dict:
    """Per factor: (a.b, B-condition, b.b) and an integral b in U solving them, plus b_i.b_j."""
    mat = matter(levels, left)
    fac = gauge_algebra(levels, left)["factors"]
    res = {}
    for g in fac:
        lam = LAMBDA[g]
        A0, B0, C0 = GT[(g, "adj")]
        xs = [(r, n) for (f, r), n in [(k, v) for k, v in mat.items() if k != "singlets"]
              if f == g]
        ab = Fr(lam, 6) * (A0 - sum(n * GT[(g, r)][0] for r, n in xs))
        bcond = B0 - sum(n * GT[(g, r)][1] for r, n in xs)
        bb = Fr(lam * lam, 3) * (sum(n * GT[(g, r)][2] for r, n in xs) - C0)
        # a = (-2, -2) in U:  a.b = -2 (x + y),  b.b = 2 x y
        sols = [(x, y) for x in range(-12, 13) for y in range(-12, 13)
                if -2 * (x + y) == ab and 2 * x * y == bb]
        res[g] = {"a.b": ab, "B": bcond, "b.b": bb, "b": sols}
    return res


def _dot(u, v):
    return u[0] * v[1] + u[1] * v[0]


def mixed_ok(levels, left) -> bool:
    """Some choice of b's has b_i.b_j = 0 for all pairs (no bi-charged hypers in these models)."""
    an = anomaly(levels, left)
    names = list(an)

    def rec(i, chosen):
        if i == len(names):
            return True
        for b in an[names[i]]["b"]:
            if all(_dot(b, c) == 0 for c in chosen) and rec(i + 1, [*chosen, b]):
                return True
        return False

    return rec(0, [])
