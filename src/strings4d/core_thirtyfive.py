"""R670-: the top Yukawa at the three-family k_Y = 5/3 point, and a fair Z6-I census (core-35).

Author: opus-5.5-high (2026-12-17). Note: notes/core-35.md. Only the primes 2 and 3.

Part A, Yukawa couplings at D4 + E7 + E8 with colour and su(2)_L inside su(6)_1 (the SU(5)-like
embedding of core-32), CP-conjugate reading, at the minimiser of the exact five-type k_Y floor
(5/3, all five signed indices 3; R664). Data: tests/data/core35_tri.json
(scripts/core35_tri_planes.py): the frozen spectrum of core-30 plus

* the untwisted plane j of every untwisted state (E_1, E_2, E_3), so that the right-moving
  H-momentum r_B of every state is known: E_j -> e_j, theta^k -> fractional parts of k v,
  v = (1/6, 1/3, -1/2) (core_twentyeight.r_b);
* the exact coefficient |B(X_1, [X_2, X_3])| of every untwisted cubic E_1 E_2 E_3 with h0
  weights summing to zero (left current algebra, normalised states): the untwisted Yukawa is
  g times this number (Dixon-Friedan-Martinec-Shenker: untwisted cubics are the 10D gauge
  coupling restricted to the matter).

Selection rules (Kobayashi, Parameswaran, Ramos-Sanchez, Zavala, arXiv:1107.2137, and
core_twentyeight.h_rule):
* gauge: full h0 weights sum to zero (every Cartan charge, colour and T3 included);
* Z6: sectors sum to 0 mod 6;
* H-momentum: n = 3, sum r_B = (1, 1, 1) exactly; n > 3, Delta_i = sum r_B,i - 1 vanishes in every
  plane with fewer than 3 twisted fields and sum |Delta_i| <= n - 3 ("H"); with "R" in addition
  Delta_i = 0 mod (6, 3, 2) (the discrete R-symmetry of each plane);
* NOT checked: the space-group (fixed-point) rule for twisted cubics (the chi-free data has no
  fixed-point labels) and the twisted correlator coefficients.
For Z6-II the cubics allowed by Z6 + H are U1 U2 U3, theta theta^2 theta^3, U3 theta^2 theta^4 and
U2 theta^3 theta^3.

Part B, the Z6-I census beyond the core-22 bounds (scripts/core35_z6i_census.py ->
tests/data/core35_z6i.json): signatures, root systems, g0 levels, frozen spectra and the Q + u^c
floor (criterion b) per class. Helpers to read it are below.
"""

from __future__ import annotations

import itertools
import json
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

F = Fraction
ROOT = Path(__file__).resolve().parents[2]
TRI35 = ROOT / "tests" / "data" / "core35_tri.json"
Z6I35 = ROOT / "tests" / "data" / "core35_z6i.json"
SECT = {"untwisted": 0, "theta": 1, "theta2": 2, "theta3": 3, "theta4": 4}
SU6_COLOUR, SU6_WEAK = (0, 0), (0, 3)
# SM types (colour, dim su(2)_L, Y); L and H_d have the same quantum numbers ("L")
SM = {"Q": ("3", 2, F(1, 6)), "u": ("3b", 1, F(-2, 3)), "d": ("3b", 1, F(1, 3)),
      "L": ("1", 2, F(-1, 2)), "e": ("1", 1, F(1)), "Hu": ("1", 2, F(1, 2)),
      "Qb": ("3b", 2, F(-1, 6)), "ub": ("3", 1, F(2, 3)), "db": ("3", 1, F(-1, 3)),
      "eb": ("1", 1, F(-1))}
DIM = {"Q": 6, "u": 3, "d": 3, "L": 2, "e": 1, "Hu": 2, "Qb": 6, "ub": 3, "db": 3, "eb": 1}
YUKAWAS = {"top": ("Q", "u", "Hu"), "down": ("Q", "d", "L"), "lepton": ("L", "e", "L")}
_W3 = {(1, 0), (-1, 1), (0, -1)}
_W3B = {(0, 1), (1, -1), (-1, 0)}


def load_tri(path: Path = TRI35) -> dict:
    raw = json.loads(path.read_text())
    raw["name"] = "D4+E7+E8"
    return raw


def r_b(k: int, j: int) -> tuple:
    from strings4d import core_twentyeight as c28

    return c28.r_b(k, j)


def five_flat(raw: dict, conj: bool = True) -> dict:
    """Exact five-type floor (all signed indices >= 3) at the su(6)_1 embedding and its
    minimiser x (reduced coordinates); also the Q + u^c floor."""
    from strings4d import core_thirty as c30
    from strings4d import core_thirtytwo as c32

    pt = c32.bal_point(raw, SU6_COLOUR, SU6_WEAK)
    p = c30.conjugate(pt) if conj else pt
    full = c30.floor(p, 3)
    qu = c30.floor(p, 3, need=("Q", "u"))
    v = c30.verify(p, tuple(full["S"]), families=3)
    return {"point": p, "full": full["exact"], "Qu": qu["exact"], "x": v["x"],
            "index": v["index"], "index_at_min": v["index_at_minimiser"],
            "free": {f"{n},{y}": c for (n, y), c in c30.light_charges(p, v["x"]).items()}}


def typed_states(raw: dict, x: list, conj: bool = True) -> list:
    """[(q tuple, kinds, (sector, plane), red, y0)] for every weight state at hypercharge x
    (reduced coordinates): kinds = SM types it can be (core_thirtyfour.sm_kind extended); y0 =
    SM singlet (colour and su(2)_L labels 0) with Y = 0, a candidate vev field."""
    from strings4d import core_thirty as c30

    fc, ic = SU6_COLOUR
    fw, iw = SU6_WEAK
    roots = [[F(v) for v in raw["roots"][fc][ic]], [F(v) for v in raw["roots"][fc][ic + 1]],
             [F(v) for v in raw["roots"][fw][iw]]]
    basis = c30.nullspace(roots, len(raw["kform"]))
    qs = [tuple(F(v, 12) for v in r) for r in raw["q12"]]
    out = []
    for lb, q, s, j in zip(raw["labels"], qs, raw["sectors"], raw["planes"], strict=True):
        red = tuple(c30._dot(q, b) for b in basis)
        y = c30._dot(red, x)
        p, qq, t2 = lb[fc][ic], lb[fc][ic + 1], lb[fw][iw]
        y0 = p == qq == t2 == 0 and y == 0
        if conj:
            p, qq, t2, y = qq, p, -t2, -y
        col = ("3" if (p, qq) in _W3 else "3b" if (p, qq) in _W3B
               else "1" if (p, qq) == (0, 0) else None)
        d = 2 if abs(t2) == 1 else 1 if t2 == 0 else None
        kinds = [k for k, v in SM.items() if v == (col, d, y)]
        out.append((q, kinds, (SECT[s], j), red, y0))
    return out


def multiplet(st: tuple) -> tuple:
    """Multiplet key of a weight state: (sector, plane, reduced charges)."""
    return (st[2][0], st[2][1], st[3])


def multiplets(states: list) -> dict:
    """SM type -> Counter of multiplet keys (sector, plane, reduced charges) -> copies (number of
    weight states / dimension of the SM irrep). Hu doubles as the conjugate of L/H_d."""
    out: dict = {k: Counter() for k in SM}
    for st in states:
        for k in st[1]:
            out[k][multiplet(st)] += 1
    return {k: {m: F(n, DIM[k]) for m, n in c.items()} for k, c in out.items()}


def sector_table(states: list) -> dict:
    """SM type -> {(sector, plane): copies}: where the multiplets live."""
    out: dict = {}
    for k, ms in multiplets(states).items():
        c: Counter = Counter()
        for (sec, pl, _), n in ms.items():
            c[(sec, pl)] += n
        out[k] = {f"{a},{b}": str(v) for (a, b), v in sorted(c.items())}
    return out


def yukawa_matrix(states: list, res: dict) -> dict:
    """Multiplet-level Yukawa structure of yukawa_cubics output `res` (H-allowed, non-zero):
    per third-field multiplet, the 0/1 matrix (first x second multiplet) and its rank."""
    import numpy as np

    trip = defaultdict(set)
    for r in res["rows"]:
        if not r["H"] or (r["coef"] is not None and r["coef"] <= 1e-6):
            continue
        i, j, k = r["idx"]
        trip[multiplet(states[k])].add((multiplet(states[i]), multiplet(states[j])))
    out = {}
    for h, pairs in trip.items():
        a = sorted({p for p, _ in pairs})
        b = sorted({q for _, q in pairs})
        m = np.zeros((len(a), len(b)))
        for p, q in pairs:
            m[a.index(p), b.index(q)] = 1
        out[h] = {"rows": a, "cols": b, "rank": int(np.linalg.matrix_rank(m))}
    return out


def cubic_rules(keys: list) -> bool:
    """Z6 + exact H-momentum (1, 1, 1) for three (sector, plane) keys."""
    if sum(k for k, _ in keys) % 6:
        return False
    rbs = [r_b(k, j) for k, j in keys]
    return [sum(r[i] for r in rbs) for i in range(3)] == [1, 1, 1]


def yukawa_cubics(raw: dict, states: list, which: str) -> dict:
    """Weight-level triples of the Yukawa `which` (top, down, lepton) with weights summing to
    zero: those passing Z6 only, Z6 + H, and for untwisted triples the exact coefficient."""
    a, b, c = YUKAWAS[which]
    coef = {tuple(sorted(t[:3])): t[3] for t in raw.get("untwisted_cubics", [])}
    by_w = defaultdict(list)
    for k, s in enumerate(states):
        if c in s[1]:
            by_w[s[0]].append(k)
    rows = []
    for i in (k for k, s in enumerate(states) if a in s[1]):
        for j in (k for k, s in enumerate(states) if b in s[1]):
            if j == i:
                continue
            tgt = tuple(-x - y for x, y in zip(states[i][0], states[j][0], strict=True))
            for k in by_w.get(tgt, []):
                if k in (i, j):
                    continue
                keys = [states[t][2] for t in (i, j, k)]
                z6 = sum(x for x, _ in keys) % 6 == 0
                if not z6:
                    continue
                h = cubic_rules(keys)
                cf = coef.get(tuple(sorted((i, j, k)))) if all(x == 0 for x, _ in keys) else None
                rows.append({"idx": (i, j, k), "keys": keys, "H": h, "coef": cf})
    sec = Counter(tuple(x for x, _ in r["keys"]) for r in rows if r["H"])
    mult = {(multiplet(states[r["idx"][0]]), multiplet(states[r["idx"][1]]),
             multiplet(states[r["idx"][2]])) for r in rows if r["H"]
            and (r["coef"] is None or r["coef"] > 1e-6)}
    return {"z6": len(rows), "z6_H": sum(r["H"] for r in rows),
            "untwisted_nonzero": sum(1 for r in rows if r["H"] and r["coef"] and r["coef"] > 1e-6),
            "untwisted_zero": sum(1 for r in rows if r["H"] and r["coef"] is not None
                                  and r["coef"] <= 1e-6),
            "coefs": sorted({round(r["coef"], 6) for r in rows if r["coef"]}),
            "sectors": {str(k): v for k, v in sec.items()}, "multiplet_triples": len(mult),
            "rows": rows}


class Singlets:
    """Sums of 1..m SM-singlet Y = 0 weight states (candidate vev fields), by total weight."""

    def __init__(self, states: list, mmax: int):
        self.idx = [k for k, st in enumerate(states) if st[4]]
        self.sums: dict = defaultdict(list)
        n = len(states[0][0])
        for m in range(1, mmax + 1):
            for combo in itertools.combinations_with_replacement(self.idx, m):
                w = tuple(sum(states[t][0][i] for t in combo) for i in range(n))
                self.sums[w].append(combo)


def lowest(states: list, fixed: list, sing: Singlets, rules: str = "H",
           with_cubic: bool = True) -> dict:
    """Lowest-degree coupling f_1 ... f_r phi_1 ... phi_m (f_i in the candidate lists `fixed`,
    distinct states; phi in `sing`, m >= 0 if with_cubic else >= 1) with weights summing to zero,
    Z6 and the H-momentum rule (core_twentyeight.h_rule; 'R' adds the discrete R rule). Returns
    the degree, one example and the (sector, plane) keys of the fixed fields of every coupling
    at that degree. Selection rules only."""
    from strings4d import core_twentyeight as c28

    n = len(states[0][0])
    best, ex, keys = None, None, set()
    for combo in itertools.product(*fixed):
        if len(set(combo)) < len(combo):
            continue
        tgt = tuple(-sum(states[t][0][i] for t in combo) for i in range(n))
        opts = list(sing.sums.get(tgt, []))
        if with_cubic and not any(tgt):
            opts.append(())
        for phis in opts:
            idx = [*combo, *phis]
            if best is not None and len(idx) > best:
                continue
            ks = [states[t][2][0] for t in idx]
            if sum(ks) % 6:
                continue
            rbs = [r_b(states[t][2][0], states[t][2][1]) for t in idx]
            if len(idx) == 2:
                ok = [sum(r[i] for r in rbs) for i in range(3)] == [1, 1, 1]
            elif len(idx) == 3:
                ok = [sum(r[i] for r in rbs) for i in range(3)] == [1, 1, 1]
            else:
                ok = c28.h_rule(ks, rbs, strong=(rules == "R"))
            if not ok:
                continue
            if best is None or len(idx) < best:
                best, ex, keys = len(idx), idx, set()
            keys.add(tuple(states[t][2] for t in combo))
    return {"degree": best, "example": ex, "keys": sorted(keys)}


# --------------------------------------------------------------------------- Part B readers


def load_z6i(path: Path = Z6I35) -> dict:
    return json.loads(path.read_text())


def z6i_best(d: dict) -> Fraction | None:
    vals = [F(r["Qu"]) for r in d["floors"] if r.get("Qu") not in (None, "capped")]
    return min(vals) if vals else None


def z6i_level1_colour(d: dict) -> list:
    from strings4d import core_thirtytwo as c32

    return [c["label"] for c in d["classes"] if c.get("g0") and c32.has_level1_colour(c["g0"])]
