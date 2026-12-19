"""R770-: colour and su(2)_L at level > 1: the glue ladder and the frozen points (core-42).

Author: opus-5.5-high (2026-12-17). Note: notes/core-42.md. Only the primes 2 and 3.

1. The ladder at level (k3, k2) (R770). Generalises R720/R730. In an even self-dual charge lattice
   Gamma, colour su(3) at level k3 and su(2)_L at level k2 have coroots h_alpha inside Gamma with
   |h_alpha|^2 = 2 k (they lie in the coroot = root lattice of the level-1 ambient algebra; the
   Dynkin label of a state x is x . h_alpha, an integer). A state x has colour weight
   lambda = sqrt(k3) pi_c(x) in the standard normalisation. If every x in Gamma has
   Y.x + t(x)/3 + d(x)/2 in Z (charge quantisation; t = triality, d = doublet parity), then
   with s3 a weight of the 3bar class and s2 a doublet weight (R720 lemma: the character is
   minus the pairing with the class (3bar, 2)), w = sqrt(k3) s3 + sqrt(k2) s2 satisfies
   (Y + w) . x in Z for all x, so v = Y + w is in Gamma (self-duality) and
   |v|^2 = |Y|^2 + 2 k3 / 3 + k2 / 2 is even. Hence

       h_J = k3 / 3 + k2 / 4 + k_Y / 4 in Z,   k_Y = 2 |Y|^2,

   i.e. k_Y = kmin(k3, k2) + 4 m. It is the simple-current weight of (3bar of su(3)_k3) x
   (2 of su(2)_k2) x e^{iY.phi} (R736): the lattice and CFT forms agree. With hidden glue c the
   condition is h_J = k3/3 + k2/4 + h_c + k_Y/4 in Z (R730 with the level-k weights).
   The saturating vector v is a root (|v|^2 = 2) only if mu = 2 k3/3 + k2/2 < 2: (1, 1) (SU(5)),
   (1, 2) and (2, 1).

2. The window (R771). Sliding the measured couplings to the string scale fixes the ratios
   k_Y : k2 : k3. The task window k_Y in [1.26, 1.7] is the level-1 statement; at higher level the
   invariant is the normalised r = k_Y / k2 (sin^2 theta_W = k2 / (k2 + k_Y) = 1 / (1 + r)) with
   k3 = k2 for alpha_3 = alpha_2. We report both the literal window and the normalised one.

3. The frozen points (R772-R774). Every frozen Z6-II census point in local/ (core-32, core-39
   builds; the R520 balanced points and E7 are level 1 colour points with su(2)_3 / su(2)_4
   factors) is scanned for colour A2 = two adjacent simple roots of equal length of any factor
   (level 2 / |alpha|^2: su(3)_2 factors, the short-root su(3)_2 of sp(6)_1) and su(2)_L = any root
   commuting with it (levels 1, 2, 3, also short roots of sp(4), sp(6), so(7)), keeping
   (k3, k2) != (1, 1) (level 1 was core-32). For each reading: the three-u^c price, and the exact
   three-family floor (core_thirty.floor) below a cap; the charge audit (R641-style: integer
   electric charge on the hidden-singlet colour singlets and triplets at the optimal Y, and the
   ladder test of R770) on whatever passes.
"""

from __future__ import annotations

import itertools
import json
import math
import os
from fractions import Fraction
from pathlib import Path

F = Fraction
HERE = Path(__file__).parent
DATA = HERE.parents[1] / "tests" / "data" / "core42_levels.json"
LEVELS = (1, 2, 3, 4, 6)
WINDOW = (F(126, 100), F(17, 10))
ZERO = F(0)


# --------------------------------------------------------------------------- R770: the ladder


def _mod(x: F, m: int) -> F:
    return x - m * math.floor(x / m)


def kmin(k3: int, k2: int, hc: F = ZERO) -> F:
    """Least positive k_Y with k3/3 + k2/4 + hc + k_Y/4 in Z (R770; hc = hidden glue weight)."""
    r = _mod(-4 * (F(k3, 3) + F(k2, 4) + hc), 4)
    return r if r > 0 else F(4)


def ladder(k3: int, k2: int, cap: F, hc: F = ZERO) -> list:
    """All allowed k_Y <= cap."""
    out, k = [], kmin(k3, k2, hc)
    while k <= cap:
        out.append(k)
        k += 4
    return out


def h_j(k3: int, k2: int, ky: F, hc: F = ZERO) -> F:
    return F(k3, 3) + F(k2, 4) + hc + ky / 4


def floor_is_root(k3: int, k2: int) -> bool:
    """Does the lattice vector saturating the floor have norm 2 (a gauge boson, GUT-like)?
    |v|^2 = mu + 2|Y|^2/2 with mu = 2 k3/3 + k2/2; at the floor |v|^2 is the least even number
    above mu, which is 2 iff mu < 2."""
    return F(2 * k3, 3) + F(k2, 2) < 2


def in_window(x: F, lo: F = WINDOW[0], hi: F = WINDOW[1]) -> bool:
    return lo <= x <= hi


def level_table(levels: tuple = LEVELS) -> list:
    """R770/R771 table for every (k3, k2): kmin, root?, ladder values in the literal window and in
    the normalised window r = k_Y / k2 in [1.26, 1.7]."""
    out = []
    for k3, k2 in itertools.product(levels, levels):
        km = kmin(k3, k2)
        raw = [k for k in ladder(k3, k2, WINDOW[1]) if in_window(k)]
        norm = [k / k2 for k in ladder(k3, k2, WINDOW[1] * k2) if in_window(k / k2)]
        out.append({"k3": k3, "k2": k2, "kmin": km, "root": floor_is_root(k3, k2),
                    "raw_window": raw, "norm_window": norm,
                    "su5_k": F(5, 3) * k2 if k3 == k2 else None})
    return out


def equal_level_only_5_3(kmax: int = 9) -> bool:
    """k3 = k2 = k: r = k_Y/k is in 5/3 + (4/k) Z (from k_Y = -7k/3 mod 4), so the normalised
    window [1.26, 1.7] holds only 5/3 while 4/k > 0.44, i.e. for k <= 9 (with primes 2, 3: up to
    k = 9; k = 12 would allow 4/3)."""
    for k in range(1, kmax + 1):
        vals = [x / k for x in ladder(k, k, WINDOW[1] * k) if in_window(x / k)]
        if vals != [F(5, 3)]:
            return False
    return True


# ------------------------------------------------------------- R772: embeddings at the points


# frozen census points (built by core-32 / core-39, never committed): <local>/core32/points and
# <local>/core39/points, with <local> = $STRINGS4D_LOCAL or the repository's local/
LOCAL = Path(os.environ.get("STRINGS4D_LOCAL", HERE.parents[1] / "local"))
POINT_DIRS = (LOCAL / "core32" / "points", LOCAL / "core39" / "points")


def point_files() -> dict:
    """label -> path of every frozen census point (core-39 copy preferred; tiny error files
    skipped)."""
    out = {}
    for d in POINT_DIRS:
        if not d.exists():
            continue
        for p in sorted(d.glob("c*.json")):
            if p.stat().st_size > 5000:
                out[p.stem] = p
    return out


def embeddings_k(path) -> list:
    """(a, b, i3, k3, al, il, k2) for every colour A2 (two adjacent simple roots of equal length in
    one factor, one per factor and length) and every su(2)_L root commuting with it (every root of
    the colour factor; one root per other factor and length). Level k = 2 / |alpha|^2."""
    from strings4d import core_thirtytwo as c32
    from strings4d import core_twenty as ct

    c32.load(path)
    pb = ct.point_b()
    fr = ct.factor_roots()
    allroots = {r for rs in fr for r in rs}
    out = []
    for i3, f in enumerate(pb["factors"]):
        seen_len = set()
        for x, y in itertools.combinations(f["simple"], 2):
            nx = ct.ip(x, x)
            if nx != ct.ip(y, y) or 2 * ct.ip(x, y) != -nx or nx in seen_len:
                continue
            seen_len.add(nx)
            k3 = F(2) / nx
            ab = tuple(u + v for u, v in zip(x, y, strict=True))
            col = {x, y, ab, ct._neg(x), ct._neg(y), ct._neg(ab)}
            for il, rs in enumerate(fr):
                kept = {}
                for r in rs:
                    if r in col or ct.ip(r, x) or ct.ip(r, y):
                        continue
                    if any(tuple(u + v for u, v in zip(r, s, strict=True)) in allroots
                           for s in col):
                        continue
                    nr = ct.ip(r, r)
                    if il != i3 and nr in kept:
                        continue
                    if ct._neg(r) in kept.get(nr, []) or r in kept.get(nr, []):
                        continue
                    kept.setdefault(nr, []).append(r)
                for nr, lst in kept.items():
                    for r in lst:
                        k2 = F(2) / nr
                        if (k3, k2) == (1, 1):
                            continue
                        out.append((x, y, i3, k3, r, il, k2))
    return out


def scan_point(label: str, path, cap: float = 8.0, max_nodes: int = 400000,
               cap_by_level: bool = False) -> list:
    """Three-u^c price and exact three-family floor (below cap) for every higher-level
    embedding and both readings; duplicates (same reduced problem) are skipped."""
    from strings4d import core_thirty as c30
    from strings4d import core_thirtytwo as c32
    from strings4d import core_twenty as ct

    out, seen = [], set()
    for a, b, i3, k3, al, il, k2 in embeddings_k(path):
        pt = c32.gen_point(path, a, b, al, i3, il, tag=f"{label}[{i3},{il}]")
        key = (k3, k2, c32.problem_key(pt))
        if key in seen:
            continue
        seen.add(key)
        facs = [f["type"] for f in ct.point_b()["factors"]]
        for reading, p in (("direct", pt), ("conj", c30.conjugate(pt))):
            rec = {"point": label, "colour": [i3, facs[i3]], "weak": [il, facs[il]],
                   "k3": str(k3), "k2": str(k2), "reading": reading}
            cand = c30.candidates(p)
            ub_idx = {t: sum(p.mults[i][3] for i, _ in cand["pos"][t]) for t in c30.TYPES}
            rec["max_index"] = ub_idx
            if min(ub_idx.values()) < 3:
                rec.update(uc=None, floor3=None, done=True, structural=True)
                out.append(rec)
                continue
            u = c32.uc_price(p)
            rec["uc"] = None if u["price"] is None else str(u["price"])
            try:
                ub = cap
                if cap_by_level:   # literal window; normalised window only at equal levels
                    ub = min(cap, 1.7 * float(k2) + 1e-6) if k3 == k2 else min(cap, 1.7 + 1e-6)
                rec["cap"] = round(ub, 4)
                # lower bound: the single-type prices (the full floor is at least each of them)
                lb = 0.0
                for t in ("u", "Q", "d", "L"):
                    pr = c30.floor(p, 3, ub=ub, need=(t,), max_nodes=max_nodes).get("exact")
                    if pr is None:
                        lb = math.inf
                        break
                    lb = max(lb, float(pr))
                if lb > ub:
                    rec.update(floor3=None, done=True, single_type_bound=True)
                    out.append(rec)
                    continue
                r = c30.floor(p, 3, ub=ub, max_nodes=max_nodes)
                rec["floor3"] = None if r.get("exact") is None else str(r["exact"])
                rec["index3"] = r.get("index")
                rec["done"] = True
                if r.get("exact") is not None:
                    rec["x"] = [str(v) for v in r["x"]]
                    rec["S"] = [[i, str(y)] for i, y in r["S"]]
            except RuntimeError:
                rec["floor3"], rec["done"] = None, False
            out.append(rec)
    return out


def run(labels: list, out_path, cap: float = 8.0, cap_by_level: bool = False,
        max_nodes: int = 400000) -> None:
    """Driver: scan the given census points and write JSON lines (one per point)."""
    pf = point_files()
    with open(out_path, "a") as fh:
        for lab in labels:
            try:
                rows = scan_point(lab, pf[lab], cap=cap, cap_by_level=cap_by_level,
                                  max_nodes=max_nodes)
            except Exception as exc:  # noqa: BLE001 - record and go on
                rows = [{"point": lab, "error": repr(exc)}]
            fh.write(json.dumps({"point": lab, "rows": rows}) + "\n")
            fh.flush()


# ------------------------------------------------------------------ R773: charge audit


def audit(pt, x: list) -> dict:
    """Charges of every hidden-singlet multiplet (any colour, any su(2)) at Y = x: those breaking
    Y + n/2 + triality/3 in Z (free fractional charges among the massless hidden singlets)."""
    from strings4d import core_thirty as c30

    bad = []
    for i in pt.quant:
        hw, nl, r, m = pt.mults[i]
        off, _ = c30.allowed_charge(hw, nl)
        y = c30._dot(r, x)
        if (y - off).denominator != 1:
            bad.append((hw, nl, str(y), m))
    return {"free_fractional": bad, "ok": not bad}


# ------------------------------------------------------------------ stored data (tests)


def load_data() -> dict:
    return json.loads(DATA.read_text())


# ------------------------------------------------ R772b: the balanced (R520) and D4+E7+E8 points


BAL_DIR = LOCAL / "core32" / "points"
BAL_NAMES = ("A2+D4+E6+E8", "A2^2+D4+E6+E8", "D4+E8^2")


def bal_raws() -> dict:
    """D4 + E7 + E8 (stored in tests/data) and the reconstructed R520 balanced points (local)."""
    from strings4d import core_thirtytwo as c32

    out = {"D4+E7+E8": c32.tri_raw()}
    for n in BAL_NAMES:
        p = BAL_DIR / f"bal-{n}.json"
        if p.exists():
            out[n] = json.loads(p.read_text())
    return out


def bal_embeddings_k(raw: dict) -> list:
    """((fc, ic), (fw, iw), k3, k2) at a balanced point: colour = adjacent simple roots ic, ic + 1
    of equal length (stored numbering) of any factor; su(2)_L = a simple root of another factor
    (one per factor) or of the colour factor orthogonal to the pair; (k3, k2) != (1, 1)."""
    import numpy as np

    kq = np.linalg.inv(np.array([[float(F(x)) for x in r] for r in raw["kform"]]))
    rts = [[np.array([float(F(x)) for x in a]) for a in rs] for rs in raw["roots"]]

    def ip(x, y):
        return 2 * float(x @ kq @ y)

    out = []
    for fc, rs in enumerate(rts):
        for ic in range(len(rs) - 1):
            n0 = ip(rs[ic], rs[ic])
            if (abs(ip(rs[ic + 1], rs[ic + 1]) - n0) > 1e-6
                    or abs(2 * ip(rs[ic], rs[ic + 1]) + n0) > 1e-6):
                continue
            k3 = F(round(2 / n0 * 6), 6)
            for fw, ws in enumerate(rts):
                for iw, r in enumerate(ws):
                    if fw == fc and (iw in (ic, ic + 1) or any(abs(ip(r, rs[x])) > 1e-6
                                                               for x in (ic, ic + 1))):
                        continue
                    k2 = F(round(2 / ip(r, r) * 6), 6)
                    if (k3, k2) == (1, 1):
                        continue
                    out.append(((fc, ic), (fw, iw), k3, k2))
                    if fw != fc:
                        break
            break   # one A2 per factor (Weyl-conjugate)
    return out


def scan_bal(name: str, raw: dict, cap: float = 8.0, max_nodes: int = 400000,
             cap_by_level: bool = False) -> list:
    from strings4d import core_thirty as c30
    from strings4d import core_thirtytwo as c32

    out = []
    for colour, weak, k3, k2 in bal_embeddings_k(raw):
        pt = c32.bal_point(raw, colour, weak)
        for reading, p in (("direct", pt), ("conj", c30.conjugate(pt))):
            rec = {"point": name, "colour": list(colour), "weak": list(weak), "k3": str(k3),
                   "k2": str(k2), "reading": reading,
                   "colour_factor": raw["factors"][colour[0]],
                   "weak_factor": raw["factors"][weak[0]]}
            cand = c30.candidates(p)
            ub_idx = {t: sum(p.mults[i][3] for i, _ in cand["pos"][t]) for t in c30.TYPES}
            rec["max_index"] = ub_idx
            if min(ub_idx.values()) < 3:
                rec.update(uc=None, floor3=None, done=True, structural=True)
                out.append(rec)
                continue
            u = c32.uc_price(p)
            rec["uc"] = None if u["price"] is None else str(u["price"])
            try:
                ub = cap
                if cap_by_level:   # literal window; normalised window only at equal levels
                    ub = min(cap, 1.7 * float(k2) + 1e-6) if k3 == k2 else min(cap, 1.7 + 1e-6)
                rec["cap"] = round(ub, 4)
                # lower bound: the single-type prices (the full floor is at least each of them)
                lb = 0.0
                for t in ("u", "Q", "d", "L"):
                    pr = c30.floor(p, 3, ub=ub, need=(t,), max_nodes=max_nodes).get("exact")
                    if pr is None:
                        lb = math.inf
                        break
                    lb = max(lb, float(pr))
                if lb > ub:
                    rec.update(floor3=None, done=True, single_type_bound=True)
                    out.append(rec)
                    continue
                r = c30.floor(p, 3, ub=ub, max_nodes=max_nodes)
                rec["floor3"] = None if r.get("exact") is None else str(r["exact"])
                rec["index3"] = r.get("index")
                rec["done"] = True
                if r.get("exact") is not None:
                    rec["x"] = [str(v) for v in r["x"]]
                    rec["S"] = [[i, str(y)] for i, y in r["S"]]
            except RuntimeError:
                rec["floor3"], rec["done"] = None, False
            out.append(rec)
    return out


# ------------------------------------------- R773: confined-charge audit with level-k factors


def full_y(path, emb: tuple, x: list) -> list:
    """Full hypercharge vector c (charge of a weight w is w . c) for a census embedding."""
    from strings4d import core_thirty as c30
    from strings4d import core_thirtytwo as c32
    from strings4d import core_twenty as ct

    a, b, _, _, al, _, _ = emb
    c32.load(path)
    n = ct.point_b()["fgram"].shape[0]
    basis = c30.nullspace([list(a), list(b), list(al)], n)
    return [sum((x[j] * basis[j][k] for j in range(len(x))), F(0)) for k in range(n)]


def _frac(v: F) -> F:
    return v - math.floor(v)


def glue_audit(path, emb: tuple, x: list, reading: str) -> dict:
    """Fractional part phi = Y + d/2 + t/3 (mod 1) of every massless chiral state, and the centre
    elements of the hidden factors (Z_N characters chi(lambda) = sum_i a_i lambda_i / N that are
    trivial on the root lattice) that reproduce phi on every state (R730 with level-k factors;
    the R641 centraliser audit: all factors not containing colour or su(2)_L count as hidden,
    a superset of the confining group, so 'no element' is a safe negative).
    Returns the phases found, the element(s) and the sum of their simple-current weights."""
    from strings4d import core_twenty as ct

    a, b, i3, _, al, il, _ = emb
    c = full_y(path, emb, x)
    pb = ct.point_b()
    sgn = 1 if reading == "direct" else -1
    facs = pb["factors"]
    hidden = [f for f in range(len(facs)) if f not in (i3, il)]

    def lab(w, r):
        return int(2 * ct.ip(w, r) / ct.ip(r, r))

    rows = []
    for w, _, _ in pb["states"]:
        p, q, d = lab(w, a), lab(w, b), lab(w, al)
        t = (p + 2 * q) % 3 if sgn > 0 else (q + 2 * p) % 3
        y = sgn * sum((u * v for u, v in zip(w, c, strict=True)), F(0))
        phi = _frac(y + F(d, 2) + F(t, 3))
        hl = [[lab(w, s) for s in facs[f]["simple"]] for f in hidden]
        rows.append((phi, hl))
    phases = sorted({str(r[0]) for r in rows})
    if all(r[0] == 0 for r in rows):
        return {"phases": phases, "free": 0, "elements": [[]], "h": ["0"]}
    den = math.lcm(*[r[0].denominator for r in rows])
    # centre characters of each hidden factor with values in (1/den) Z
    chars = []
    for f in hidden:
        sim = facs[f]["simple"]
        cart = [[lab(s, t) for t in sim] for s in sim]   # cart[j][i] = label of alpha_j at i
        opts = []
        for av in itertools.product(range(den), repeat=len(sim)):
            if all(sum(av[i] * cart[j][i] for i in range(len(sim))) % den == 0
                   for j in range(len(sim))):
                opts.append(av)
        chars.append(opts)
    found = []
    for combo in itertools.product(*chars):
        ok = True
        for phi, hl in rows:
            s = sum((F(sum(ai * li for ai, li in zip(av, lv, strict=True)), den)
                     for av, lv in zip(combo, hl, strict=True)), F(0))
            if _frac(s) != phi:
                ok = False
                break
        if ok:
            found.append([[hidden[k], facs[hidden[k]]["type"], list(av)]
                          for k, av in enumerate(combo) if any(av)])
    return {"phases": phases, "free": None if found else "no centre element",
            "elements": found[:8], "n_elements": len(found)}


def factor_parts(path, emb: tuple, x: list) -> dict:
    """k_Y split over the simple factors (M-orthogonal projection of c onto the span of each
    factor's coroot directions G^-1 alpha) and the u(1) remainder; also the projection vectors."""
    import sympy as sp

    from strings4d import core_twenty as ct

    c = full_y(path, emb, x)
    pb = ct.point_b()
    g = pb["fgram"]
    m = 2 * g
    gi = g.inv()
    cv = sp.Matrix([sp.Rational(str(v)) for v in c])
    tot = (cv.T * m * cv)[0, 0]
    parts, vecs, acc = {}, {}, 0
    for fi, f in enumerate(pb["factors"]):
        a = sp.Matrix.hstack(*[gi * sp.Matrix([sp.Rational(str(z)) for z in s])
                               for s in f["simple"]])
        comp = a * ((a.T * m * a).inv() * (a.T * m * cv))
        k = (comp.T * m * comp)[0, 0]
        if k:
            parts[f"{fi}:{f['type']}"] = str(k)
            vecs[fi] = [F(str(v)) for v in comp]
            acc += k
    parts["u(1)"] = str(tot - acc)
    return {"kY": str(tot), "parts": parts, "vecs": vecs}


def bl_signs(path, emb: tuple, x: list, reading: str, colour_factor: int) -> dict:
    """R593 test at a Pati-Salam-like hit: B - L = 2 x (colour-factor part of Y). Charges of the
    SM-singlet weight states (colour labels 0, su(2)_L label 0, Y = 0) under B - L; if all
    nonzero ones share a sign, no D-flat vev breaks the colour factor to SU(3) x U(1)
    (Kempf-Ness, torus case; B - L is orthogonal to t_A when that holds)."""
    from strings4d import core_twenty as ct

    a, b, _, _, al, _, _ = emb
    fp = factor_parts(path, emb, x)
    bl = fp["vecs"][colour_factor]
    c = full_y(path, emb, x)
    pb = ct.point_b()
    sgn = 1 if reading == "direct" else -1

    def lab(w, r):
        return int(2 * ct.ip(w, r) / ct.ip(r, r))

    pos = neg = 0
    ta = [sum((s[0][j] for s in pb["states"]), F(0)) for j in range(len(c))]
    for w, _, _ in pb["states"]:
        if lab(w, a) or lab(w, b) or lab(w, al):
            continue
        if sum((u * v for u, v in zip(w, c, strict=True)), F(0)) != 0:
            continue
        q = sgn * 2 * sum((u * v for u, v in zip(w, bl, strict=True)), F(0))
        pos += q > 0
        neg += q < 0
    bl_ta = sum((u * v for u, v in zip(ta, bl, strict=True)), F(0))
    return {"pos": pos, "neg": neg, "bl_dot_tA": str(bl_ta),
            "obstructed": (pos == 0 or neg == 0) and bl_ta == 0}
