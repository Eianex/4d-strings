"""Astra's two tests at the su(6)_1 point with k_Y = 5/3 (astra-line22, R680-).

Author: opus-5.5-high (2026-12-17). Note: notes/astra-line22.md. Only the primes 2 and 3.

The point: Z6-II D4 + E7 + E8 (core-trinification), g0 = su(6)_1 + su(3)_1^3 + su(2)_1 + su(2)_3
+ u(1)^6, colour and su(2)_L inside su(6)_1 (core-32 SU(5)-like embedding), CP-conjugate reading,
the exact three-family hypercharge of core-30/34 (k_Y = 5/3). Data: tests/data/core30_trinification
.json (403 net chiral weight states, invariant form, simple roots).

Conventions (checked by `labels_ok`): a state is a weight q (rational row); a Cartan direction c
acts by the plain dot product q . c; the invariant form on roots/weights is (a, b) = 2 a K^-1 b
(K = kform); the Dynkin label of q along a root r is 2 (q, r) / (r, r). In the CP-conjugate
reading the left-handed states are the weights -q.

(1) R641 charge audit with the full centralizer of Y: Q = Y + T3 on every state; the roots of g0
    with r . c = 0 split into simple components; colour = the component holding the colour roots;
    every other component except su(2)_L confines with its own centre (closure of its fundamental
    coweights mod 1). free = fractional Q with no colour and no confining centre charge;
    violations = min over centre elements of the weights whose e^{2 pi i Q} differs.
(2) R642-style breaking patterns: break a subset of the confining components; a state is light if
    it is chiral under K' = SU(3) x SU(2) x U(1)_Y x (kept components) (net index of its K'
    projection nonzero); require no light free fractional state and no light centre violation.
(3) one-loop couplings at k_Y = 5/3 with the light SM content (with and without spacetime SUSY).
(4) since (1) passes at the exact floor 5/3, the physical-charge floor at this embedding is 5/3:
    no quantised search is needed (it could only return a value >= the unquantised floor).

    python scripts/astra_line22.py      # ~30 s; writes tests/data/astra_line22.json
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import sympy as sp  # noqa: E402

from strings4d import core_thirty as c30  # noqa: E402
from strings4d import core_thirtytwo as c32  # noqa: E402

OUT = ROOT / "tests" / "data" / "astra_line22.json"


def _r(x) -> sp.Rational:
    return sp.Rational(str(x))


class Point:
    """The su(6)_1 point: weights, roots of every g0 factor, pairing and the hypercharge."""

    def __init__(self, conj: bool = True):
        raw = c32.tri_raw()
        self.raw = raw
        self.conj = conj
        sgn = -1 if conj else 1
        self.q = [tuple(F(sgn * v, 12) for v in r) for r in raw["q12"]]
        self.n = len(raw["kform"])
        self.kinv = sp.Matrix([[_r(x) for x in r] for r in raw["kform"]]).inv()
        self.ki = [[F(str(self.kinv[i, j])) for j in range(self.n)] for i in range(self.n)]
        self.simple = [[tuple(F(x) for x in a) for a in rs] for rs in raw["roots"]]
        self.factors = [tuple(f) for f in raw["factors"]]
        self.pos = [self._positive(f) for f in range(len(self.simple))]
        self.sector = raw["sectors"]
        # colour, su(2)_L
        (fc, ic), (fw, iw) = c32.SU6_COLOUR, c32.SU6_WEAK
        self.colour_roots = [self.simple[fc][ic], self.simple[fc][ic + 1]]
        self.weak_root = self.simple[fw][iw]
        pt = c32.su6_point(conj)
        fl = c30.floor(pt, 3)
        self.floor = fl
        self.x = fl["x"]
        y = c32.full_y(raw, c32.SU6_COLOUR, c32.SU6_WEAK, self.x)
        # the reduced rows of pt are (+-q) . b_j and x solves for them: Y(state) = (+-q) . y
        self.c = y
        self.ky = self.form_c(self.c)

    # ------------------------------------------------------------------ algebra
    def ip(self, a, b) -> F:
        """(a, b) = 2 a K^-1 b."""
        return 2 * sum((a[i] * self.ki[i][j] * b[j] for i in range(self.n) if a[i]
                        for j in range(self.n) if b[j]), F(0))

    def label(self, w, r) -> F:
        return 2 * self.ip(w, r) / self.ip(r, r)

    def form_c(self, c) -> F:
        k = [[_r(x) for x in r] for r in self.raw["kform"]]
        return F(str(sum(c[i] * k[i][j] * c[j] for i in range(self.n) for j in range(self.n))))

    def _positive(self, f: int) -> list:
        """positive roots of factor f by closure over its simple roots (all simply laced)."""
        simple = self.simple[f]
        pos = list(simple)
        n2 = self.ip(simple[0], simple[0])
        grown = True
        while grown:
            grown = False
            for a in list(pos):
                for b in simple:
                    s = tuple(u + v for u, v in zip(a, b, strict=True))
                    if self.ip(s, s) == n2 and s not in pos:
                        pos.append(s)
                        grown = True
        return pos

    def Y(self, w) -> F:
        return c30._dot(w, self.c)

    def T3(self, w) -> F:
        return self.label(w, self.weak_root) / 2

    def Q(self, w) -> F:
        return self.Y(w) + self.T3(w)


def labels_ok(p: Point) -> int:
    """number of (state, simple root) pairs whose stored Dynkin label differs from 2(q,r)/(r,r)
    (on the unconjugated weights); 0 checks the pairing convention."""
    bad = 0
    for lb, row in zip(p.raw["labels"], p.raw["q12"], strict=True):
        w = tuple(F(v, 12) for v in row)
        for f, rs in enumerate(p.simple):
            for i, r in enumerate(rs):
                bad += p.label(w, r) != lb[f][i]
    return bad


# ------------------------------------------------------------------ (1) centralizer audit

def components(p: Point, roots: list) -> list:
    """split a set of positive roots (closed under the centralizer) into simple components,
    each with a simple system (positive roots that are not sums of two positive ones)."""
    left = set(roots)
    out = []
    while left:
        comp = [min(left)]
        left.remove(comp[0])
        for r in comp:
            nb = {t for t in left if p.ip(r, t)}
            comp.extend(sorted(nb))
            left -= nb
        cs = set(comp)
        simple = [r for r in comp
                  if not any(tuple(u - v for u, v in zip(r, s, strict=True)) in cs for s in comp)]
        out.append({"pos": comp, "simple": simple, "rank": len(simple)})
    return out


def centre(p: Point, comp: dict, weights: list) -> list:
    """centre elements of a component as phase vectors (one Fraction mod 1 per weight): closure
    of the fundamental coweights (inverse Cartan matrix rows)."""
    s = comp["simple"]
    cart = sp.Matrix([[p.label(a, b) for b in s] for a in s])   # A_ij = <a_i, b_j^vee>
    inv = cart.inv()
    labs = [[p.label(w, b) for b in s] for w in weights]
    gens = []
    for i in range(len(s)):
        # coweight omega_i^vee: <lambda, omega_i^vee> = sum_j (A^-1)_{j i} label_j (A sym. here)
        gens.append(tuple(F(str(sum(inv[j, i] * _r(lw[j]) for j in range(len(s))))) % 1
                          for lw in labs))
    zero = tuple(F(0) for _ in weights)
    els, todo = {zero}, [zero]
    while todo:
        e = todo.pop()
        for g in gens:
            t = tuple((a + b) % 1 for a, b in zip(e, g, strict=True))
            if t not in els:
                els.add(t)
                todo.append(t)
    return sorted(els)


def name_of(comp: dict) -> str:
    """su(n) name of a type-A component (rank r, r(r+1)/2 positive roots)."""
    r, n = comp["rank"], len(comp["pos"])
    return f"su({r + 1})" if n == r * (r + 1) // 2 else f"rank{r}/{n}"


def audit(p: Point) -> dict:
    """the R641 audit at the 5/3 hypercharge."""
    W = p.q
    cent = []
    for f in range(len(p.pos)):
        kept = [r for r in p.pos[f] if c30._dot(r, p.c) == 0]
        for comp in components(p, kept):
            comp["factor"] = f
            cent.append(comp)
    col = [k for k, cp in enumerate(cent) if any(r in cp["pos"] for r in p.colour_roots)]
    weak = [k for k, cp in enumerate(cent) if p.weak_root in cp["pos"]]
    assert len(col) == 1 and len(weak) == 1
    col, weak = col[0], weak[0]
    units = [k for k in range(len(cent)) if k not in (col, weak)]
    Q = [p.Q(w) for w in W]
    frac = [q.denominator != 1 for q in Q]
    centres = {k: centre(p, cent[k], W) for k in [col] + units}
    charged = {k: [any(e[n] for e in centres[k]) for n in range(len(W))] for k in centres}
    rec = {"k_Y": str(p.ky), "components": [], "colour": col, "weak": weak, "units": units}
    for k, cp in enumerate(cent):
        rec["components"].append({"id": k, "factor": cp["factor"],
                                  "factor_type": list(p.factors[cp["factor"]]),
                                  "name": name_of(cp), "pos_roots": len(cp["pos"]),
                                  "role": "colour" if k == col else
                                  "su(2)_L" if k == weak else "confining"})
    rec["comps"] = cent
    rec["Q"] = Q
    rec["frac"] = frac
    rec["centres"] = centres
    rec["charged"] = charged
    return rec


def evaluate(p: Point, a: dict, keep: list, mask: list | None = None) -> dict:
    """free and violation counts with colour + the confining units `keep` (centre product);
    violations: min over central elements z of the states (in `mask`) with e^{2 pi i Q} != z."""
    n = len(p.q)
    mask = mask or [True] * n
    conf = [a["colour"]] + list(keep)
    carried = [any(a["charged"][k][i] for k in conf) for i in range(n)]
    free = [a["frac"][i] and not carried[i] for i in range(n)]
    phase = [q % 1 for q in a["Q"]]
    best, bestz = None, None
    for combo in itertools.product(*[a["centres"][k] for k in conf]):
        z = [sum((e[i] for e in combo), F(0)) % 1 for i in range(n)]
        bad = [i for i in range(n) if mask[i] and z[i] != phase[i]]
        if best is None or len(bad) < len(best):
            best, bestz = bad, z
    return {"free": free, "bad": best, "z": bestz}


def projection(p: Point, a: dict, keep: list, w) -> tuple:
    """K' Cartan projection: Y, colour labels, su(2)_L label, labels of the kept units."""
    out = [p.Y(w), p.label(w, p.colour_roots[0]), p.label(w, p.colour_roots[1]), p.T3(w)]
    cent = a["comps"]
    for k in keep:
        out += [p.label(w, r) for r in cent[k]["simple"]]
    return tuple(out)


def chiral_mask(p: Point, a: dict, keep: list) -> list:
    """state i is K'-chiral if N(proj_i) - N(-proj_i) != 0 (left-handed weights)."""
    pr = [projection(p, a, keep, w) for w in p.q]
    cnt = Counter(pr)
    return [cnt[t] - cnt[tuple(-v for v in t)] != 0 for t in pr]


def patterns(p: Point, a: dict) -> list:
    out = []
    for r in range(len(a["units"]) + 1):
        for broken in itertools.combinations(a["units"], r):
            keep = [u for u in a["units"] if u not in broken]
            ev = evaluate(p, a, keep)
            ch = chiral_mask(p, a, keep)
            evl = evaluate(p, a, keep, ch)
            out.append({"broken": list(broken), "keep": keep,
                        "free": sum(ev["free"]), "viol": len(ev["bad"]),
                        "chiral": sum(ch),
                        "free_light": sum(1 for i, f in enumerate(ev["free"]) if f and ch[i]),
                        "viol_light": len(evl["bad"])})
    return out


# ------------------------------------------------------------------ light content

def colour_dim(t) -> int:
    lab = (t[1], t[2])
    if lab in ((1, 0), (-1, 1), (0, -1)):
        return 3
    if lab in ((0, 1), (1, -1), (-1, 0)):
        return -3
    return 1 if lab == (0, 0) else 0


def light_content(p: Point, a: dict, keep: list) -> dict:
    """weights of the K'-net index (positive classes): {(Y, colour 3/-3/1, su(2)_L dim, kept units
    the weight is charged under): number of weights}."""
    pr = [projection(p, a, keep, w) for w in p.q]
    cnt = Counter(pr)
    out: Counter = Counter()
    for t in set(pr):
        n = cnt[t] - cnt[tuple(-v for v in t)]
        if n <= 0:
            continue
        i, hs = 4, []
        for k in keep:
            r = a["comps"][k]["rank"]
            hs.append(any(t[i:i + r]))
            i += r
        units = tuple(k for k, h in zip(keep, hs, strict=True) if h)
        out[(t[0], colour_dim(t), 2 if t[3] else 1, units)] += n
    return dict(out)


def sm_extras(content: dict) -> list:
    """SM-charged weights beyond three families, as (dim3, dim2, Y, number of SM multiplets)."""
    fam = {(F(1, 6), 3, 2): 18, (F(-2, 3), -3, 1): 9, (F(1, 3), -3, 1): 9, (F(-1, 2), 1, 2): 6,
           (F(1), 1, 1): 3}
    tot: Counter = Counter()
    for (y, c3, d2, _), n in content.items():
        if y == 0 and c3 == 1 and d2 == 1:
            continue
        tot[(y, c3, d2)] += n
    out = []
    for (y, c3, d2), n in sorted(tot.items()):
        n -= fam.get((y, c3, d2), 0)
        if n:
            dim = abs(c3) * d2
            assert n % dim == 0
            out.append((abs(c3), d2, y, n // dim))
    return out


# ------------------------------------------------------------------ (3) one-loop couplings

def nonsusy_prediction(extras: list, m_extra: float, k_y: float = 5 / 3,
                       kaplunovsky: float | None = None, scalars: bool = False) -> dict:
    """One loop without spacetime SUSY: SM (3 families, one Higgs doublet) from M_Z to M_string,
    plus the extra chiral fermions (dim3, dim2, Y, n) (Weyl, left-handed; with scalars=True also a
    complex scalar partner for each) above m_extra. alpha_Y^-1 = k_Y alpha_u^-1 at M_string,
    alpha_2,3^-1 = alpha_u^-1, M_string = g_string * kaplunovsky (alpha_u fixed by alpha_em)."""
    import numpy as np

    from strings4d import gauge_running as gr
    ks = kaplunovsky or gr.KAPLUNOVSKY
    db = np.zeros(3)
    for d3, d2, y, n in extras:
        s = np.array(gr._dynkin(d3, d2, y))
        db += n * s * (2 / 3 + (1 / 3 if scalars else 0.0))
    c = np.array([0.6 * k_y, 1.0, 1.0])
    au = 40.0
    for _ in range(400):
        ms = math.sqrt(4 * math.pi / au) * ks
        rest = gr.SM_B / (2 * math.pi) * math.log(ms / gr.M_Z)
        if m_extra < ms:
            rest = rest + db / (2 * math.pi) * math.log(ms / max(m_extra, gr.M_Z))
        new = (gr.ALPHA_EM_INV_MZ - 5 / 3 * rest[0] - rest[1]) / (k_y + 1)
        if abs(new - au) < 1e-12:
            break
        au = 0.5 * au + 0.5 * new
    a = c * au + rest
    _, s2, als = gr.observables(a)
    return {"alpha_u_inv": au, "m_string": ms, "sin2": float(s2),
            "alpha_s": float(als) if a[2] > 0 else float("nan")}


def susy_prediction(extras: list, m_extra: float, m_susy: float = 1.0e3) -> dict:
    """One loop with spacetime SUSY (gauge_running.one_loop_prediction, k_Y = 5/3): MSSM above
    M_SUSY plus the extra chiral superfields above m_extra (>= M_SUSY)."""
    from strings4d import gauge_running as gr
    th = [gr.Threshold(m_extra, [(d3, d2, y, n) for d3, d2, y, n in extras], "extras")] \
        if extras else []
    r = gr.one_loop_prediction(th, m_susy)
    return {k: r[k] for k in ("alpha_u_inv", "m_string", "sin2", "alpha_s")}


def couplings(extras: list) -> list:
    """the coupling table: SUSY / non-SUSY, extras heavy (at M_string) or light at a scale."""
    rows = []
    for label, m in (("extras at M_string", 1e30), ("extras at 1e10 GeV", 1e10),
                     ("extras at 1 TeV", 1e3)):
        for ms in (1e3, 1e4):
            r = susy_prediction(extras if m < 1e29 else [], max(m, ms), ms)
            rows.append({"susy": True, "m_susy": ms, "case": label, **r})
        for sc in (False, True):
            r = nonsusy_prediction(extras if m < 1e29 else [], m, scalars=sc)
            rows.append({"susy": False, "scalars": sc, "case": label, **r})
    from strings4d import gauge_running as gr
    r = gr.string_prediction(gr.Setup(m_susy=1e3))
    rows.append({"susy": True, "m_susy": 1e3, "case": "MSSM two loops (string_prediction)",
                 **{k: r[k] for k in ("alpha_u_inv", "m_string", "sin2", "alpha_s")}})
    return rows


# ------------------------------------------------------------------ cross-check, summary

def quant_crosscheck(p: Point) -> dict:
    """core_thirty's own light-charge rule on the hidden-singlet multiplets (Q_em + triality/3
    integer), at the minimiser x: an independent check of the audit. verify(quant='all') also
    asks the charge to be forced on the flat (genericity); we report both."""
    pt = c32.su6_point(p.conj)
    v = c30.verify(pt, tuple(p.floor["S"]), quant="all")
    bad = []
    for i in pt.quant:
        hw, nl, r, _ = pt.mults[i]
        off, _ = c30.allowed_charge(hw, nl)
        if (c30._dot(r, p.x) - off).denominator != 1:
            bad.append(i)
    return {"exact": str(v["exact"]), "hidden_singlet_multiplets": len(pt.quant),
            "allowed_at_minimiser": not bad, "forced_and_allowed": v["quant_ok"]}


def family_dflat(p: Point, a: dict) -> dict:
    """Cartan-level D-flat direction (R642 style) that breaks the family su(3) (the confining
    unit of factor 1) keeping SU(3) x SU(2) x U(1)_Y: vevs of SM-singlet weights with Y = 0,
    |phi_i|^2 = n_i >= 0, sum n_i w_i = -lam t_A (lam >= 1: the FI term xi ~ Tr Q_A > 0 of the
    anomalous U(1) is cancelled, sign as in Dine-Seiberg-Witten), with
    n_j >= 1 on a weight charged under the family su(3). Necessary condition only (no F-terms,
    root D-terms checked as 'no two vev weights differ by a root of g0')."""
    import numpy as np
    from scipy.optimize import linprog
    fam = next(u for u in a["units"] if a["comps"][u]["factor"] == 1)
    sim = a["comps"][fam]["simple"]
    cand = [i for i, w in enumerate(p.q) if p.Y(w) == 0 and p.T3(w) == 0
            and p.label(w, p.colour_roots[0]) == 0 and p.label(w, p.colour_roots[1]) == 0]
    charged = [i for i in cand if any(p.label(p.q[i], r) for r in sim)]
    ta = [sum((w[j] for w in p.q), F(0)) for j in range(p.n)]
    A = np.array([[float(p.q[i][j]) for i in cand] + [float(ta[j])] for j in range(p.n)])
    roots = [r for f in range(len(p.pos)) for r in p.pos[f]]
    rs = set(roots) | {tuple(-v for v in r) for r in roots}
    banned: set = set()
    found, clashes = None, []
    for _ in range(60):                       # ban one field of a root clash and retry
        found = None
        for j in charged:
            if j in banned:
                continue
            lb = [((1.0 if i == j else 0.0), (0.0 if i in banned else None)) for i in cand]
            lb.append((1.0, None))          # FI term cancelled: sum n_i w_i = -lam t_A
            r = linprog(-np.ones(len(cand) + 1), A_eq=A, b_eq=np.zeros(p.n),
                        A_ub=np.ones((1, len(cand) + 1)), b_ub=[100.0], bounds=lb,
                        method="highs")
            if r.status == 0:
                found = {"seed": j, "support": [cand[k] for k in range(len(cand))
                                                if r.x[k] > 1e-9], "fi": float(r.x[-1])}
                break
        if found is None:
            break
        sup = found["support"]
        clashes = [(i, k) for i, k in itertools.combinations(sup, 2)
                   if tuple(u - v for u, v in zip(p.q[i], p.q[k], strict=True)) in rs]
        if not clashes:
            break
        i, k = clashes[0]
        banned.add(k if i == found["seed"] else i)
    if found is None:
        return {"candidates": len(cand), "family_charged": len(charged), "flat": False,
                "banned": len(banned)}
    sup = found["support"]
    unb = [r for r in a["comps"][fam]["pos"]
           if all(p.ip(p.q[i], r) == 0 for i in sup)]
    left = {k: sum(1 for r in a["comps"][k]["pos"] if all(p.ip(p.q[i], r) == 0 for i in sup))
            for k in a["units"]}
    return {"candidates": len(cand), "family_charged": len(charged), "flat": True,
            "t_A_zero": not any(ta), "banned": len(banned), "family_roots_unbroken": len(unb),
            "unit_roots_unbroken": left,
            "support": sup, "fi_coefficient": found["fi"], "root_clashes": len(clashes)}


def summary() -> dict:
    p = Point()
    a = audit(p)
    ev = evaluate(p, a, a["units"])
    pats = patterns(p, a)
    fam_keep = [u for u in a["units"] if a["comps"][u]["factor"] != 1]
    lc_all = light_content(p, a, a["units"])
    lc_fam = light_content(p, a, fam_keep)
    lc_none = light_content(p, a, [])
    fam_unit = [u for u in a["units"] if a["comps"][u]["factor"] == 1]
    fam_types = {(F(1, 6), 3, 2), (F(-2, 3), -3, 1), (F(1, 3), -3, 1), (F(-1, 2), 1, 2),
                 (F(1), 1, 1)}
    families_charged = {f"{k[0]} {k[1]} {k[2]}": n for k, n in lc_all.items()
                        if (k[0], k[1], k[2]) in fam_types and fam_unit[0] in k[3]}
    extras = sm_extras(lc_fam)
    out = {
        "k_Y": str(p.ky), "labels_mismatch": labels_ok(p), "floor_S": [[i, str(y)]
                                                                       for i, y in p.floor["S"]],
        "y": [str(v) for v in p.c], "states": len(p.q),
        "components": a["components"],
        "fractional": sum(a["frac"]),
        "fractional_charges": sorted({str(q % 1) for q, f in zip(a["Q"], a["frac"],
                                                                     strict=True) if f}),
        "free": sum(ev["free"]), "violations": len(ev["bad"]),
        "patterns": pats,
        "families_in_unit": fam_unit, "families_charged_under_unit": families_charged,
        "light_all_kept": sum(lc_all.values()), "light_family_broken": sum(lc_fam.values()),
        "light_all_broken": sum(lc_none.values()),
        "extras_family_broken": [[d3, d2, str(y), n] for d3, d2, y, n in extras],
        "extras_all_broken": [[d3, d2, str(y), n] for d3, d2, y, n in sm_extras(lc_none)],
        "quant_crosscheck": quant_crosscheck(p),
        "family_dflat": family_dflat(p, a),
        "couplings": couplings(extras),
    }
    return out


def main():
    out = summary()
    OUT.write_text(json.dumps(out, indent=1, default=str))
    for k, v in out.items():
        if k not in ("patterns", "couplings", "y"):
            print(k, v)
    for r in out["couplings"]:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    print("wrote", OUT)


if __name__ == "__main__":
    main()
