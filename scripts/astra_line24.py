"""Full massless spectrum, vector-like pairs and two-loop su(6) unification at the su(6)_1
k_Y = 5/3 point (astra-line24, R700-).

Author: opus-5.5-high (2026-12-17). Note: notes/astra-line24.md. Only the primes 2 and 3.

    python scripts/astra_line24.py --rebuild   # ~10 min: rebuild the point, every sigma class
    python scripts/astra_line24.py             # analysis from tests/data/astra_line24.json
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from collections import Counter
from fractions import Fraction as F
from functools import cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import numpy as np  # noqa: E402

from strings4d import gauge_running as gr  # noqa: E402

DATA = ROOT / "tests" / "data" / "astra_line24.json"


# ------------------------------------------------------------------ (0) rebuild (slow)

def rebuild() -> dict:
    """Rebuild the D4 + E7 + E8 point (core_trinification, the code of core-30 / astra-line23)
    and store, in the rational weight basis of core30_trinification.json, the weights of the
    untwisted and theta states and of EVERY sigma eigenclass j = 0..5 of the theta^2 and theta^3
    ground states T_2, T_3 (the chi-free method fixes sigma on T_k only up to a scalar, so the
    helicity classes are an input; here they are kept all, to be selected by anomalies)."""
    from strings4d import core_thirty as c30
    from strings4d import core_trinification as tri
    from strings4d import core_twentysix as c26

    t0 = time.time()
    tri.levels()
    sp_ = tri.spectrum()
    m = sp_["m"]
    raw = json.loads(c30.TRI_DATA.read_text())
    w = np.array([mu for s in sp_["cw"] for mu in sp_["cw"][s]], dtype=complex)
    binv = np.linalg.inv(w[raw["basis_rows"]])

    def q12(mus) -> list:
        if len(mus) == 0:
            return []
        x = 12 * (np.array(mus, dtype=complex) @ binv)
        assert np.abs(x.imag).max() < 1e-6 and np.abs(x.real - np.rint(x.real)).max() < 1e-5
        return np.rint(x.real).astype(int).tolist()

    out = {"note": "astra-line24: weights (12 q, basis of core30_trinification.json) of the "
                   "untwisted and theta states and of every sigma class of T_2 and T_3",
           "sectors": {s: q12(sp_["cw"][s]) for s in ("untwisted", "theta")},
           "classes": {}}
    print("spectrum", f"{time.time() - t0:.0f}s", flush=True)
    for k in (2, 3):
        g = c26._ground_weights(m, k, tri.K)
        out["classes"][str(k)] = {str(j): q12(g.get(j, [])) for j in range(6)}
        print("T", k, {j: len(v) for j, v in out["classes"][str(k)].items()},
              f"{time.time() - t0:.0f}s", flush=True)
    return out



# ------------------------------------------------------------------ data and group theory

RAW = ROOT / "tests" / "data" / "core30_trinification.json"
SECTORS = ("untwisted", "theta", "theta2", "theta3", "theta4")
HELICITY = {"theta2_L": 2, "theta2_R": 5, "theta3_L": 3}   # the choice of core-30 (frozen)
NAMES = ["su(6)_1", "su(3)_1 [f1]", "su(3)_1 [f2]", "su(3)_1 [f3]", "su(2)_1", "su(2)_3"]
LEVELS = [1, 1, 1, 1, 1, 3]
SU6_CONJ = (0, 2, 1, 4, 3)   # su(6) Dynkin chain here is 4-1-0-2-3: conjugation swaps 4<->3, 1<->2


def load() -> tuple[dict, dict]:
    return json.loads(RAW.read_text()), json.loads(DATA.read_text())


@cache
def _exact():
    import sympy as sp
    raw = json.loads(RAW.read_text())
    k = sp.Matrix([[sp.Rational(x) for x in r] for r in raw["kform"]])
    kinv = k.inv()
    roots = [[sp.Matrix([sp.Rational(x) for x in a]) for a in f] for f in raw["roots"]]
    cms, cov = [], []
    for f in roots:
        g = [[(a.T * kinv * b)[0, 0] for b in f] for a in f]
        cms.append(np.array([[int(2 * g[i][j] / g[j][j]) for j in range(len(f))]
                             for i in range(len(f))]))
        # q . cov[i] = Dynkin label i (rational row vectors)
        cov.append([[F(str(x)) for x in (2 * kinv * a / (a.T * kinv * a)[0, 0])] for a in f])
    return k, cms, cov


def kform() -> np.ndarray:
    return np.array(_exact()[0].tolist(), dtype=object).astype(float)


def cartan_matrices() -> list:
    return _exact()[1]


def labels_of(q12: list) -> tuple:
    """Dynkin labels under the six simple factors of g0 of the weight q = q12 / 12."""
    out = []
    for f in _exact()[2]:
        lab = []
        for c in f:
            v = sum((F(a, 12) * b for a, b in zip(q12, c, strict=True)), F(0))
            assert v.denominator == 1
            lab.append(int(v))
        out.append(tuple(lab))
    return tuple(out)


def neg(rows: list) -> list:
    return [[-x for x in r] for r in rows]


def assemble(d: dict, choice: dict = HELICITY) -> dict:
    """{sector: [q12]} for a helicity choice: theta^2 left class a, theta^4 = CPT of the theta^2
    right class a', theta^3 left class b (the theta^3 right class is the CPT image, not added)."""
    c2, c3 = d["classes"]["2"], d["classes"]["3"]
    return {"untwisted": d["sectors"]["untwisted"], "theta": d["sectors"]["theta"],
            "theta2": c2[str(choice["theta2_L"])], "theta4": neg(c2[str(choice["theta2_R"])]),
            "theta3": c3[str(choice["theta3_L"])]}


def gs_ratios(q12: np.ndarray, k: np.ndarray, n: int = 8, seed: int = 0) -> np.ndarray:
    """Tr (q.x)^3 / [(t.x) (x K x)] on random x, t = Tr q. Anomaly freedom with one
    Green-Schwarz axion and the gravitational condition Tr(Q_A Q_a^2) = k_a Tr Q_A / 24 (K-norm of a
    level-k half coroot = k) is exactly: the ratio is 1/8 for every x."""
    q = q12 / 12.0
    t = q.sum(axis=0)
    xs = np.random.default_rng(seed).normal(size=(n, q.shape[1]))
    return np.array([((q @ x) ** 3).sum() / ((t @ x) * (x @ k @ x)) for x in xs])


def gs_exact(q12: list, k) -> bool:
    """Exact version: D_abc = Tr q_a q_b q_c equals (1/24)(t_a K_bc + t_b K_ca + t_c K_ab)."""
    import sympy as sp
    q = np.array(q12, dtype=np.int64)
    d = np.einsum("ia,ib,ic->abc", q, q, q)
    t = [sp.Rational(int(x), 12) for x in q.sum(axis=0)]
    n = q.shape[1]
    for a in range(n):
        for b in range(a, n):
            for c in range(b, n):
                rhs = (t[a] * k[b, c] + t[b] * k[c, a] + t[c] * k[a, b]) / 24
                if sp.Rational(int(d[a, b, c]), 1728) != rhs:
                    return False
    return True


def helicity_scan(d: dict) -> list:
    """Every assignment of the non-empty sigma classes to the twisted helicities; anomalies."""
    k = kform()
    c2 = [j for j, v in d["classes"]["2"].items() if v]
    c3 = [j for j, v in d["classes"]["3"].items() if v]
    out = []
    for a in c2:
        for ap in c2:
            for b in c3:
                ch = {"theta2_L": int(a), "theta2_R": int(ap), "theta3_L": int(b)}
                q = np.array([r for s in assemble(d, ch).values() for r in s])
                r = gs_ratios(q, k)
                out.append({**ch, "states": len(q), "consistent": bool(np.allclose(r, 0.125)),
                            "ratio_spread": float(r.max() - r.min())})
    return out


# ------------------------------------------------------------------ irreps (highest-weight peeling)

def _height(top, inv) -> float:
    return sum(float(np.sum(i @ np.array(x))) for i, x in zip(inv, top, strict=True))


def peel(labs: list, facs: tuple = tuple(range(6))) -> Counter:
    """Irreps (tuples of highest weights) of the product of the factors `facs`."""
    from strings4d import core_twentyone as c21
    cms = cartan_matrices()
    inv = [np.linalg.inv(cms[f].astype(float)) for f in facs]
    fw: dict = {}
    wts = Counter(tuple(lb[f] for f in facs) for lb in labs)
    dec: Counter = Counter()
    while wts:
        top = max(wts, key=lambda t: (_height(t, inv), t))
        m = wts[top]
        dec[top] += m
        parts = []
        for f, hw in zip(facs, top, strict=True):
            if (f, hw) not in fw:
                fw[(f, hw)] = list(c21._freudenthal(cms[f], hw).items())
            parts.append(fw[(f, hw)])
        for combo in itertools.product(*parts):
            wts[tuple(x for x, _ in combo)] -= m * int(np.prod([y for _, y in combo]))
        wts = Counter({k: v for k, v in wts.items() if v})
        assert all(v > 0 for v in wts.values()), "peeling failed"
    return dec


def conj(hw: tuple, f: int) -> tuple:
    if f == 0:
        return tuple(hw[i] for i in SU6_CONJ)
    return tuple(reversed(hw))


@cache
def dim(hw: tuple, f: int) -> int:
    from strings4d import core_twentyone as c21
    return int(sum(c21._freudenthal(cartan_matrices()[f], hw).values()))


@cache
def casimir(hw: tuple, f: int) -> F:
    """C(R), long roots of length^2 2 in the factor's own normalisation (T(fund) = 1/2)."""
    import sympy as sp
    cm = sp.Matrix(cartan_matrices()[f].tolist())
    g = cm.inv()
    lam = sp.Matrix(hw)
    rho = sp.Matrix([1] * len(hw))
    return F(str((lam.T * g * (lam + 2 * rho))[0, 0] / 2))


def dynkin_index(hw: tuple, f: int) -> F:
    """T(R) = dim(R) C(R) / dim(adjoint)."""
    r = len(hw)
    nadj = r * (r + 2)            # A_r
    return F(dim(hw, f)) * casimir(hw, f) / nadj


SU6_NAMES = {(0, 0, 0, 0, 0): "1", (0, 0, 0, 0, 1): "6", (0, 0, 0, 1, 0): "6b",
             (0, 1, 0, 0, 0): "15", (0, 0, 1, 0, 0): "15b", (1, 0, 0, 0, 0): "20"}


def full_irreps(sect: dict) -> dict:
    """g0 irreps per sector (with multiplicity) and in total."""
    per = {s: peel([labels_of(r) for r in rows]) for s, rows in sect.items()}
    tot: Counter = Counter()
    for c in per.values():
        tot += c
    return {"per_sector": per, "total": tot}


def vector_like(dec: Counter, facs: tuple) -> dict:
    """Pairs R + Rbar (min of the two multiplicities) and the net remainder, for irreps of the
    product of `facs` (hw tuples aligned with facs)."""
    seen, pairs, net = set(), Counter(), Counter()
    for hw, m in dec.items():
        if hw in seen:
            continue
        c = tuple(conj(x, f) for x, f in zip(hw, facs, strict=True))
        seen |= {hw, c}
        mc = dec.get(c, 0)
        if c == hw:
            pairs[hw] += m      # real/pseudo-real: self-conjugate
            continue
        p = min(m, mc)
        if p:
            pairs[hw] += p
        if m > mc:
            net[hw] += m - mc
        elif mc > m:
            net[c] += mc - m
    return {"pairs": pairs, "net": net}


def project(dec: Counter, facs: tuple) -> Counter:
    """Irreps of g0 restricted to the factors `facs`, multiplicity times dims of the others."""
    out: Counter = Counter()
    for hw, m in dec.items():
        other = int(np.prod([dim(hw[f], f) for f in range(6) if f not in facs]))
        out[tuple(hw[f] for f in facs)] += m * other
    return out


def exact_pairs(rows: list) -> dict:
    """States whose exact opposite weight (every Cartan charge, U(1)s included) is also massless."""
    c = Counter(map(tuple, rows))
    paired = sum(min(n, c.get(tuple(-x for x in q), 0)) for q, n in c.items() if any(q))
    zero = c.get(tuple([0] * len(rows[0])), 0)
    return {"states": len(rows), "in_exact_pairs": int(paired), "all_charges_zero": int(zero)}


# ------------------------------------------------------------------ betas

def n1_betas(dec: Counter) -> dict:
    """One- and two-loop N = 1 coefficients of the six non-abelian factors of g0 from the irreps
    (convention of gauge_running.susy_betas: d alpha_a^-1/dt = -b_a/2pi - b_ab alpha_b/8pi^2)."""
    cg = [F(6), F(3), F(3), F(3), F(2), F(2)]
    b = [-3 * c for c in cg]
    bb = [[F(0)] * 6 for _ in range(6)]
    for a in range(6):
        bb[a][a] = -6 * cg[a] ** 2
    for hw, m in dec.items():
        dims = [dim(hw[f], f) for f in range(6)]
        for a in range(6):
            s = dynkin_index(hw[a], a) * m * int(np.prod([dims[f] for f in range(6) if f != a]))
            if not s:
                continue
            b[a] += s
            bb[a][a] += 2 * s * cg[a]
            for c in range(6):
                bb[a][c] += 4 * s * casimir(hw[c], c)
    return {"b": b, "bb": bb}


@cache
def hypercharge() -> list:
    """Dual vector of the exact k_Y = 5/3 hypercharge (astra-line23 / core-30)."""
    sys.path.insert(0, str(ROOT / "scripts"))
    import astra_line23 as a23
    return a23.hypercharge()


def sm_content(sect: dict, y: list) -> Counter:
    """SM irreps {(colour hw, weak hw, Y): n} of every massless state (colour = su(6) simple
    roots 0, 1; su(2)_L = root 3; Y = q . y)."""
    by_y: dict = {}
    for rows in sect.values():
        for r in rows:
            lb = labels_of(r)[0]
            yy = sum((F(a, 12) * b for a, b in zip(r, y, strict=True)), F(0))
            by_y.setdefault(yy, []).append(((lb[0], lb[1]), (lb[3],)))
    from strings4d import core_twentyone as c21
    cm3, cm2 = np.array([[2, -1], [-1, 2]]), np.array([[2]])
    out: Counter = Counter()
    for yy, ls in by_y.items():
        wts = Counter(ls)
        while wts:
            top = max(wts, key=lambda t: (sum(t[0]) + t[1][0], t))
            m = wts[top]
            out[(top[0], top[1][0], yy)] += m
            for w3, n3 in c21._freudenthal(cm3, top[0]).items():
                for w2, n2 in c21._freudenthal(cm2, top[1]).items():
                    wts[(w3, w2)] -= m * n3 * n2
            wts = Counter({k: v for k, v in wts.items() if v})
            assert all(v > 0 for v in wts.values())
    return out


def _d3(hw) -> int:
    return {(0, 0): 1, (1, 0): 3, (0, 1): 3}[tuple(hw)]


def sm_vector_like(sm: Counter) -> dict:
    pairs, net = Counter(), Counter()
    seen = set()
    for (c, w, y), m in sm.items():
        key = (c, w, y)
        cc = ((c[1], c[0]), w, -y)
        if key in seen:
            continue
        seen |= {key, cc}
        mc = sm.get(cc, 0)
        if cc == key:
            pairs[key] += m
            continue
        if min(m, mc):
            pairs[key] += min(m, mc)
        if m != mc:
            net[key if m > mc else cc] += abs(m - mc)
    return {"pairs": pairs, "net": net}


def chiral_list(sm: Counter) -> list:
    """[(d3, d2, Y, n)] for gauge_running.susy_betas."""
    return [(_d3(c), w + 1, y, m) for (c, w, y), m in sm.items() if _d3(c) > 1 or w or y]


def extras_list(sm: Counter) -> list:
    """Everything SM-charged except three MSSM families and one Higgs pair (matched by
    (dim_3, dim_2, |Y|), enough for the betas)."""
    pool = Counter()
    for d3, d2, y, n in chiral_list(sm):
        pool[(d3, d2, abs(y))] += n
    for d3, d2, y, n in gr.MSSM:
        key = (d3, d2, abs(y))
        assert pool[key] >= n, key
        pool[key] -= n
    return [(d3, d2, y, n) for (d3, d2, y), n in pool.items() if n]


# ------------------------------------------------------------------ running

def _bisect(f, lo: float, hi: float, n: int = 50) -> float:
    flo = f(lo)
    for _ in range(n):
        mid = 0.5 * (lo + hi)
        if (f(mid) > 0) == (flo > 0):
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def low_energy(v: float, susy: bool, two_loop: bool, extras: list | None = None,
               m_x: float | None = None, m_susy: float = 1.0e3) -> dict:
    """alpha_1^-1 = alpha_2^-1 = alpha_3^-1 = alpha_u^-1 at the su(6) breaking scale v (GUT
    normalisation = k_Y = 5/3, R691); alpha_u fixed by alpha_em(M_Z); y_t(v) fixed by
    y_t(M_Z). SUSY: MSSM (+ extras at m_x) down to m_susy, DR -> MS, SM below (two-loop
    gauge_running.run_down). Non-SUSY: SM with one Higgs doublet from v to M_Z."""
    th = [gr.Threshold(m_x, extras)] if extras and m_x and m_x < v else []
    setup = gr.Setup(m_susy=m_susy, thresholds=th, two_loop=two_loop)

    def run(au: float, yt2: float):
        with np.errstate(all="ignore"):
            if susy:
                return gr.run_down(au, v, setup, yt2)
            return gr._integrate(np.full(3, au), yt2, math.log(v), math.log(gr.M_Z),
                                 (gr.SM_B, gr.SM_BB, gr.SM_YT), False, two_loop)

    def resid(au: float, yt2: float) -> float:
        a, _ = run(au, yt2)
        r = gr.observables(a)[0] - gr.ALPHA_EM_INV_MZ
        return r if np.isfinite(r) and np.all(a > 0) else -1e9

    yt2 = 0.4
    for _ in range(2 if two_loop else 1):     # y_t enters only at two loops
        au = _bisect(lambda x, y2=yt2: resid(x, y2), 5.0, 60.0, 32)
        if not two_loop:
            break

        def ytres(y2: float, au: float = au) -> float:
            yv = run(au, y2)[1]
            return (yv - gr.YT_MZ ** 2) if np.isfinite(yv) else 1e9
        yt2 = _bisect(ytres, 0.01, 2.0, 18)
    a, _ = run(au, yt2)
    _, s2, als = gr.observables(a)
    ok = abs(resid(au, yt2)) < 0.05
    return {"v": v, "alpha_u_inv": float(au) if ok else float("nan"),
            "sin2": float(s2) if ok else float("nan"),
            "alpha_s": float(als) if ok else float("nan"),
            "yt_v": math.sqrt(yt2)}


def window(susy: bool, two_loop: bool, tol: float, vs: np.ndarray) -> list:
    ok = []
    for v in vs:
        r = low_energy(float(v), susy, two_loop)
        if (abs(r["sin2"] / gr.SIN2_MZ - 1) < tol and abs(r["alpha_s"] / gr.ALPHA_S_MZ - 1) < tol):
            ok.append(float(v))
    return [min(ok), max(ok)] if ok else []


def best_v(susy: bool, two_loop: bool, target: str = "sin2") -> dict:
    goal = gr.SIN2_MZ if target == "sin2" else gr.ALPHA_S_MZ
    lv = _bisect(lambda x: low_energy(10 ** x, susy, two_loop)[target] - goal, 12.0, 18.5, 22)
    return low_energy(10 ** lv, susy, two_loop)


def above_v(v: float, alpha_u_inv: float, b: list, bb: list, levels: list = LEVELS,
            two_loop: bool = True, idx: int = 0) -> dict:
    """Run the g0 factors (N = 1, one or two loops, unknown Yukawas dropped) from M_string =
    g 5.27e17 GeV, alpha_a^-1 = k_a alpha_string^-1, down to v; alpha_string fixed by
    alpha_{su(6)}(v) = alpha_u(v). Also the smallest alpha_a^-1 met on the way (perturbativity)."""
    bv = np.array([float(x) for x in b])
    bbm = np.array([[float(x) for x in r] for r in bb])
    lv = np.array(levels, dtype=float)

    def run(ainv_s: float):
        ms = math.sqrt(4 * math.pi / ainv_s) * gr.KAPLUNOVSKY
        a = lv * ainv_s
        n = max(8, int(abs(math.log(ms / v)) * 40))
        h = (math.log(v) - math.log(ms)) / n
        amin = a.min()

        def f(a):
            d = -bv / (2 * math.pi)
            if two_loop:
                d = d - bbm @ (1 / a) / (8 * math.pi ** 2)
            return d
        for _ in range(n):
            k1 = f(a)
            k2 = f(a + h / 2 * k1)
            k3 = f(a + h / 2 * k2)
            k4 = f(a + h * k3)
            a = a + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            amin = min(amin, a.min())
        return a, ms, amin

    ainv = _bisect(lambda x: run(x)[0][idx] - alpha_u_inv, 3.0, 80.0, 50)
    a, ms, amin = run(ainv)
    return {"alpha_str_inv": float(ainv), "m_string": float(ms), "v_over_ms": float(v / ms),
            "alpha_inv_at_v": [float(x) for x in a], "min_alpha_inv": float(amin)}


def b6_max(v: float, alpha_u_inv: float, alpha_str_inv_min: float = 1.0) -> float:
    """Largest one-loop b_6 for which alpha_string^-1 = alpha_u^-1(v) - b_6/2pi ln(M_s/v) stays
    >= alpha_str_inv_min, with M_s = g_s 5.27e17 GeV evaluated at that edge."""
    ms = math.sqrt(4 * math.pi / alpha_str_inv_min) * gr.KAPLUNOVSKY
    return 2 * math.pi * (alpha_u_inv - alpha_str_inv_min) / math.log(ms / v)


def extras_scan(extras: list, v: float, masses: tuple) -> list:
    out = []
    for mx in masses:
        r = low_energy(v, True, True, extras, mx)
        out.append({"m_x": mx, **r})
    return out


# ------------------------------------------------------------------ main analysis

def _s(x) -> str:
    return str(x)


def analysis(d: dict) -> dict:
    scan = helicity_scan(d)
    sect = assemble(d)
    rows = [r for s in SECTORS for r in sect[s]]
    raw = json.loads(RAW.read_text())
    assert Counter(map(tuple, rows)) == Counter(map(tuple, raw["q12"])), "not the frozen 403"
    irr = full_irreps(sect)
    tot = irr["total"]
    su6 = project(tot, (0,))
    vl6 = vector_like(su6, (0,))
    vlg = vector_like(tot, tuple(range(6)))
    betas = n1_betas(tot)
    y = hypercharge()
    sm = sm_content(sect, y)
    smv = sm_vector_like(sm)
    b_full, _ = gr.susy_betas(chiral_list(sm))
    ext = extras_list(sm)
    b_ext, _ = gr.susy_betas(ext)
    b_mssm, _ = gr.susy_betas(gr.MSSM)
    # R555 check: "reversed labels" as conjugation in the stored su(6) root order
    wrong = Counter()
    for hw, m in su6.items():
        wrong[hw[0]] += m
        wrong[tuple(reversed(hw[0]))] -= m
    # su(6) content above v if the extras sat at M_string: three 15 + 6 x 6b (families) and 6 + 6b
    b6_min = F(-18) + 3 * F(2) + 7 * F(1, 2) + F(1, 2)
    vs = np.geomspace(1e15, 1e17, 41)
    res: dict = {
        "class_dims": {k: {j: len(v) for j, v in d["classes"][k].items()} for k in ("2", "3")},
        "theta3_cpt": Counter(map(tuple, d["classes"]["3"]["3"]))
        == Counter(map(tuple, neg(d["classes"]["3"]["5"]))),
        "theta3_class1_selfconjugate": Counter(map(tuple, d["classes"]["3"]["1"]))
        == Counter(map(tuple, neg(d["classes"]["3"]["1"]))),
        "helicity_scan": scan,
        "consistent": [s for s in scan if s["consistent"]],
        "gs_exact": gs_exact(rows, _exact()[0]),
        "sector_counts": {s: len(sect[s]) for s in SECTORS},
        "su6_content": {SU6_NAMES.get(k[0], str(k[0])): v for k, v in su6.items()},
        "su6_pairs": {SU6_NAMES.get(k[0], str(k[0])): v for k, v in vl6["pairs"].items()},
        "su6_net": {SU6_NAMES.get(k[0], str(k[0])): v for k, v in vl6["net"].items()},
        "su6_per_sector": {s: {SU6_NAMES.get(k[0], str(k[0])): v
                               for k, v in project(irr["per_sector"][s], (0,)).items()}
                           for s in SECTORS},
        "g0_irreps": [[str(k), v] for k, v in sorted(tot.items(), key=str)],
        "g0_multiplets": sum(tot.values()),
        "g0_pairs": sum(vlg["pairs"].values()), "g0_net": sum(vlg["net"].values()),
        "g0_net_irreps": [[str(k), v] for k, v in sorted(vlg["net"].items(), key=str)],
        "exact_pairs": exact_pairs(rows),
        "r555_wrong_conjugation": {SU6_NAMES.get(k, str(k)): v for k, v in wrong.items()
                                   if v > 0},
        "exact_pairs_su6_charged": exact_pairs([r for r in rows if any(labels_of(r)[0])]),
        "betas": {"names": NAMES, "b": [_s(x) for x in betas["b"]],
                  "bb": [[_s(x) for x in r] for r in betas["bb"]]},
        "b6_net_only": _s(F(-18) + sum(dynkin_index(k[0], 0) * v for k, v in vl6["net"].items())),
        "b6_min_su6_completion": _s(b6_min),
        "hypercharge": [_s(x) for x in y],
        "sm_content": [[str(k[0]), k[1], _s(k[2]), v] for k, v in sorted(sm.items(), key=str)],
        "sm_pairs": [[str(k[0]), k[1], _s(k[2]), v] for k, v in sorted(smv["pairs"].items(),
                                                                        key=str)],
        "sm_net": [[str(k[0]), k[1], _s(k[2]), v] for k, v in sorted(smv["net"].items(),
                                                                      key=str)],
        "b_sm_full": [float(x) for x in b_full], "b_mssm": [float(x) for x in b_mssm],
        "b_extras": [float(x) for x in b_ext],
        "extras": [[a, b, _s(c), n] for a, b, c, n in ext],
    }
    print("scan/irreps done", flush=True)
    # ---- running
    run: dict = {}
    for susy in (True, False):
        tag = "susy" if susy else "nosusy"
        for tl in (False, True):
            k = f"{tag}_{'2l' if tl else '1l'}"
            run[k] = {"table": [low_energy(v, susy, tl) for v in (1e15, 1e16, 1.5e16, 2e16,
                                                                    3e16, 1e17)],
                      "best_v_sin2": best_v(susy, tl, "sin2"),
                      "window_3pc": window(susy, tl, 0.03, vs),
                      "window_5pc": window(susy, tl, 0.05, vs),
                      "window_10pc": window(susy, tl, 0.10, np.geomspace(1e12, 1e18, 49))}
            print(k, run[k]["best_v_sin2"], run[k]["window_3pc"], flush=True)
    bs = run["susy_2l"]["best_v_sin2"]
    run["susy_2l"]["best_v_alpha_s"] = best_v(True, True, "alpha_s")
    v0, a0 = bs["v"], bs["alpha_u_inv"]
    run["above_full_2l"] = above_v(v0, a0, betas["b"], betas["bb"])
    run["above_full_1l"] = above_v(v0, a0, betas["b"], betas["bb"], two_loop=False)
    run["above_min_1l"] = above_v(v0, a0, [b6_min], [[0]], levels=[1], two_loop=False)
    run["b6_max"] = {"alpha_str_inv_1": b6_max(v0, a0, 1.0),
                     "alpha_str_inv_10": b6_max(v0, a0, 10.0)}
    run["extras_scan"] = extras_scan(ext, v0, (1e3, 1e6, 1e9, 1e12, 1e14, 1e15, 3e15, v0))
    # non-SUSY above v: Weyl fermions only (-11/3 C + 2/3 T) or with all scalars (+1/3 T)
    nb = run["nosusy_2l"]["best_v_sin2"]
    t6 = float(betas["b"][0]) + 18
    run["nosusy_b6"] = {"fermions": -22 + 2 / 3 * t6, "fermions_scalars": -22 + t6}
    run["above_nosusy_1l"] = above_v(nb["v"], nb["alpha_u_inv"],
                                     [run["nosusy_b6"]["fermions"]], [[0]], levels=[1],
                                     two_loop=False)
    res["running"] = run
    return res


def main() -> None:
    if "--rebuild" in sys.argv:
        DATA.write_text(json.dumps(rebuild()) + "\n")
    d = json.loads(DATA.read_text())
    d.pop("analysis", None)
    d["analysis"] = analysis(d)
    DATA.write_text(json.dumps(d, default=float) + "\n")
    a = d["analysis"]
    print(json.dumps({k: a[k] for k in ("consistent", "su6_content", "su6_pairs", "su6_net",
                                        "g0_pairs", "g0_net", "exact_pairs", "betas",
                                        "b6_net_only", "b_extras", "sm_net")}, default=str))
    print(json.dumps(a["running"], default=float, indent=0)[:6000])


if __name__ == "__main__":
    main()
