# ruff: noqa: E501
"""D = 0 and F = 0 vacua of the rigid T = 0 models that have a cubic top and reach the Standard Model (task t0-top).

For a hypercharge of a t0_top_rigid.py block file: neutral singlets, every neutral monomial of degree 3, 4 (and 5 with DEG = 5) that
gauge charge, twist and (cubic) H-momentum allow - more than the exact rules allow, so F = 0 is safe - and a mixed-integer search (HiGHS, deterministic) of a large set S of single-weight values with
  sum_S w c = 0, w > 0   no two members in one gauge multiplet   no F source: no allowed monomial with all fields but one in S
  the gauge group fixing S = colour x weak x U(1)_Y x a semisimple hidden group (lazy cuts).
First the fields that the non-abelian D-terms keep off are removed (refine).  Then the masses: terms (X Xb S) and (X Xb S S) of the charged fields, as the largest matching (an upper bound of the rank:
allowed is not non-zero), and which Q, u^c, H of the top survive it.  The D = 0 relation is re-solved in exact fractions.
Run: CENSUS_PKL=DIR PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE BLOCK.json INDEX[,INDEX...] DEG SECONDS OUT.json [SIGN [BLOCK]]   (SIGN 1: smallest S, not a large one; BLOCK 1: also the right-momentum rule on the monomials)
     ... FILE survey HYPER.json OUT.json   (refine only)
     ... FILE final VAC.json SURVEY.json INDEX[,INDEX...] OUT.json   (top coupling with all rules, in the vacuum)
"""

import itertools
import json
import pickle
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, milp
from t0_top_rigid import PKL, Model, name_of, pairs

import strings4d.rigid_census_vacua as rv
import strings4d.rigid_wl_three as tw


def setup(b, cm=None, stored=False):
    """Exact model, the embedding that belongs to the stored Y, and the labels of every field; stored = census fields (fast, no rules)."""
    tag, pi, a = b["lattice"], b["plane"], tuple(b["a"])
    plane = pickle.loads((PKL / f"census_{tag}.pkl").read_bytes())["planes"][pi - 1]
    rec = pickle.loads((PKL / f"models_{tag}.pkl").read_bytes())[pi - 1, a]
    if stored and cm is None:
        sys.path.insert(0, str(Path(__file__).parent.parent / "rigid/census/vacua"))
        from cv import Census

        cm = Census(name_of(tag), pi, a, rec)
    cm = cm or rv.CensusModel(name_of(tag), plane["u"], plane["w"], a)
    fm = Model(tag, pi, rec, plane)
    mo, y = cm.M, tuple(Fr(x) for x in b["Y"])
    for v in fm.all:
        if (fm.factor(v[0]), fm.factor(v[2])) != tuple(b["class"]):
            continue
        e = [tuple(Fr(str(round(x * 6))) / 6 for x in z) for z in v]
        if any(mo.ip(z, y) for z in e):
            continue
        lab = [tuple(mo.ip(q, z) for z in (*e, y)) for q in mo.fields]
        if abs(sum((x[:3] in ((1, 0, 1), (0, 1, 1))) * ((x[3] == Fr(1, 6)) - (x[3] == Fr(-1, 6))) for x in lab)) == 3:
            return cm, e, y, lab
    raise ValueError("embedding not found")


def same_multiplet(cm, p, q):
    """Two weights of one gauge multiplet joined by a root: then an off-diagonal D-term could survive."""
    return tuple(a - b for a, b in zip(p, q, strict=True)) in cm.rs and cm.twist[p] == cm.twist[q] and cm.hmom[p] == cm.hmom[q]


def simple(mo, roots):
    """Simple roots of one factor for a generic ordering."""
    f = [Fr(1000003 ** (i % 5) + 7919 * i * i) for i in range(mo.n)]
    pos = [r for r in roots if sum((a * b for a, b in zip(f, r, strict=True)), Fr(0)) > 0]
    ps = {tuple(r) for r in pos}
    s = [r for r in pos if not any(tuple(a - b for a, b in zip(r, t, strict=True)) in ps for t in pos)]
    if len(s) == 1 or len(roots) != len(s) * (len(s) + 1):  # A1, or not of type A (then the test below is not used)
        return s
    path = [next(r for r in s if sum(mo.ip(r, t) != 0 for t in s) == 2)] if len(s) > 1 else s
    while len(path) < len(s):
        path.append(next(r for r in s if r not in path and mo.ip(r, path[-1]) != 0))
    return path


def refine(cm, e, y, cands):
    """Neutral fields that D = 0 of the non-abelian hidden factors leaves on: the torus relation, and for every factor SU(n) with only
    fundamentals (or only antifundamentals) fewer than n of them, all of them off (their D-term is then a sum of < n rank-one positive
    matrices proportional to 1, so zero).  Returns the surviving fields and [colour, weak, U(1)s, factors] of what fixes them."""
    mo = cm.M
    com = [r for r in mo.roots if all(mo.ip(r, z) == 0 for z in (*e, y))]
    fac = [simple(mo, f) for f in mo.factors(com)] if com else []
    fac = [f for f in fac if sum(mo.ip(r, t) != 0 for r in f for t in f) == 3 * len(f) - 2]  # chains only
    on, log = list(cands), []
    while True:
        ok, al, _ = tw.d_flat_support(mo, on, None)
        al = al if ok else []
        off = set()
        for f in fac:
            hw = Counter(tuple(int(mo.ip(q, r)) for r in f) for q in al if all(mo.ip(q, r) >= 0 for r in f) and any(mo.ip(q, r) for r in f))
            n = len(f) + 1
            a, b = (1, *[0] * (n - 2)), (*[0] * (n - 2), 1)
            for x in (a, b):
                if hw and set(hw) == {x} and hw[x] < n:
                    off |= {q for q in al if any(mo.ip(q, r) for r in f)}
                    log.append(f"SU({n}): {hw[x]} fundamentals")
        if len(al) == len(on) and not off:
            break
        on = [q for q in al if q not in off]
        if not on:
            break
    return on, tw.stabiliser(mo, e, on), log


def monomials(cm, ne, deg, block=False):
    """Allowed neutral monomials (sorted index tuples in ne) up to degree deg, through sums of halves."""
    q = np.array([[int(6 * x) for x in cm.M.fields[i]] for i in ne], dtype=np.int64)
    out = []
    for d in range(3, deg + 1):
        h = d // 2
        left = defaultdict(list)
        for c in itertools.combinations_with_replacement(range(len(ne)), h):
            left[(-q[list(c)].sum(0)).tobytes()].append(c)
        for c in itertools.combinations_with_replacement(range(len(ne)), d - h):
            for z in left.get(q[list(c)].sum(0).tobytes(), ()):
                if z[-1] <= c[0]:
                    m = (*z, *c)
                    if cm.rules([cm.M.fields[ne[i]] for i in m], block=block) == "pass":
                        out.append(m)
    return out


def source_degree(cm, on, ne):
    """Lowest degree of a monomial S^k (k >= 3) or S^k x (x a neutral outside S, k >= 2) with zero charge and twist sum 0 mod 6: below it
    F = 0 is exact.  Integer programming, one per x; None = no such monomial of any degree (F = 0 to all orders)."""
    fs = cm.M.fields
    q = np.array([[int(6 * x) for x in fs[i]] for i in on], float).T
    t = np.array([cm.twist[fs[i]] for i in on], float)
    best, terms, late = None, 0, 0
    for x in [None, *[i for i in ne if i not in set(on)]]:
        rhs = np.zeros(22) if x is None else -np.array([int(6 * z) for z in fs[x]], float)
        tx = 0 if x is None else cm.twist[fs[x]]
        a = np.vstack([np.c_[q, np.zeros(22)], np.r_[t, -6.0], np.r_[np.ones(len(on)), 0.0]])
        s = milp(np.r_[np.ones(len(on)), 0], constraints=LinearConstraint(a, np.r_[rhs, -tx, 3 if x is None else 2], np.r_[rhs, -tx, np.inf]),
                 integrality=np.ones(len(on) + 1), bounds=Bounds(0, 400), options={"time_limit": 3})
        late += s.status == 1  # undecided or not minimal
        if s.x is None:
            continue
        terms += 1
        d = round(s.x[:-1].sum()) + (x is not None)
        best = d if best is None else min(best, d)
    return best, terms, late


def solve(cm, e, ne, mons, seconds, sign=-1):
    mo = cm.M
    fs = [mo.fields[i] for i in ne]
    n = len(ne)
    g = np.array([[float(x) for x in mo.gvec(q)] for q in fs]).T
    rows, lo, hi = [], [], []

    def add(r, a, b):
        rows.append(r), lo.append(a), hi.append(b)

    for r in g:
        add(np.r_[r, np.zeros(n)], 0, 0)
    for i in range(n):
        r = np.zeros(2 * n)
        r[i], r[n + i] = 1, -1
        add(r, -np.inf, 0)  # w <= b
        r = np.zeros(2 * n)
        r[i], r[n + i] = -1, 1 / 400
        add(r, -np.inf, 0)  # w >= b / 400
    for i, j in itertools.combinations(range(n), 2):
        if same_multiplet(cm, fs[i], fs[j]):
            r = np.zeros(2 * n)
            r[n + i] = r[n + j] = 1
            add(r, 0, 1)
    bad = {frozenset(m[:k] + m[k + 1:]) for m in mons for k in range(len(m))}
    bad = [s for s in bad if not any(t < s for t in bad)]
    for s in bad:
        r = np.zeros(2 * n)
        r[[n + i for i in s]] = 1
        add(r, 0, len(s) - 1)
    r = np.r_[np.zeros(n), np.ones(n)]
    add(r, 1, n)
    sm = [r for r in mo.roots if any(mo.ip(r, z) for z in e)]  # roots that touch colour or weak: all but 6 + 2 must be broken
    keep = {tuple(z) for z in mo.roots if all(mo.ip(z, q) == 0 for q in fs)}
    for r in sm:
        if tuple(r) not in keep:
            add(np.r_[np.zeros(n), np.array([mo.ip(r, q) != 0 for q in fs], float)], 1, n)
    t0, cuts = time.time(), 0
    while time.time() - t0 < seconds:
        s = milp(np.r_[np.zeros(n), sign * np.ones(n)], constraints=LinearConstraint(np.array(rows), lo, hi), integrality=np.r_[np.zeros(n), np.ones(n)],
                 bounds=Bounds(0, 1), options={"time_limit": max(5, seconds - time.time() + t0), "mip_rel_gap": 0.3})
        if s.x is None:
            return {"status": s.message, "cuts": cuts, "F-forbidden sets": len(bad)}
        on = [i for i in range(n) if s.x[n + i] > 0.5]
        got = tw.stabiliser(mo, e, [fs[i] for i in on])
        if got[:3] == (6, 2, 1):
            return {"status": "found", "w": [float(s.x[i]) for i in on], "S": [ne[i] for i in on], "group": got, "cuts": cuts, "F-forbidden sets": len(bad)}
        # U(1)s still unbroken (orthogonal to the unbroken roots): each must be charged on a member.  This excludes sets where that
        # generator would sit inside an unbroken hidden non-abelian factor, so "infeasible" after such cuts is not a proof.
        ub = [r for r in mo.roots if all(mo.ip(r, fs[i]) == 0 for i in on)]
        k = tw.nullspace([mo.gvec(z) for z in [fs[i] for i in on] + ub], mo.n)
        new = {tuple(mo.ip(z, q) != 0 for q in fs) for z in k}
        new = {x for x in new if any(x)}
        for x in new:
            add(np.r_[np.zeros(n), np.array(x, float)], 1, n)
        cuts += len(new)
        if not new:
            return {"status": "no cut", "group": got}
    return {"status": "time", "cuts": cuts, "F-forbidden sets": len(bad)}


def masses(cm, lab, on):
    """Largest matching of the charged fields by allowed terms X Xb S and X Xb S S; what is left, by label."""
    fs = cm.M.fields
    q = np.array([[int(6 * x) for x in f] for f in fs], dtype=np.int64)
    key = {q[i].tobytes(): i for i in range(len(fs))}
    ins = [(i,) for i in on] + list(itertools.combinations_with_replacement(on, 2))
    ch = [i for i, x in enumerate(lab) if any(x)]
    m = np.zeros((len(fs), len(fs)), int)
    for i in ch:
        for s in ins:
            j = key.get((-q[i] - q[list(s)].sum(0)).tobytes())
            if j is not None and not m[i, j] and cm.rules([fs[i], fs[j], *[fs[z] for z in s]], block=False) == "pass":
                m[i, j] = m[j, i] = 1
    left = {}
    for x in sorted({x for x in lab if any(x)}):
        a = [i for i, z in enumerate(lab) if z == x]
        b = [i for i, z in enumerate(lab) if z == tuple(-w for w in x)]
        if not b:
            left[x] = (len(a), 0, len(a))
            continue
        r, c = linear_sum_assignment(-m[np.ix_(a, b)])
        k = int(m[np.ix_(a, b)][r, c].sum())
        left[x] = (len(a), k, len(a) - k)
    return left, m


def main(blocks, idx, deg, seconds, out, sign="-1", block=""):
    res = []
    bl = json.loads(Path(blocks).read_text())
    for z in idx.split(","):
        b = bl[int(z)]
        t0 = time.time()
        cm, e, y, lab = setup(b, stored=True)
        fs = cm.M.fields
        ne = [i for i, x in enumerate(lab) if not any(x)]
        good, grp, log = refine(cm, e, y, [fs[i] for i in ne])
        ne = [i for i in ne if fs[i] in set(good)]
        mons = monomials(cm, ne, int(deg), bool(block)) if grp[:3] == (6, 2, 1) else []
        r = {k: b[k] for k in ("lattice", "plane", "roots", "a", "class", "kY")}
        r |= {"neutrals": len(ne), "neutrals after non-abelian D = 0": [log, grp], "neutral monomials, by degree": dict(Counter(map(len, mons)))}
        if grp[:3] == (6, 2, 1):
            r["tried"] = {}
            for dd in range(int(deg), 1, -1):  # F = 0 up to degree dd - 1 of the F-terms; dd = 2: D = 0 only
                v = solve(cm, e, ne, [m for m in mons if len(m) <= dd], float(seconds), int(sign))
                r["tried"][dd] = v["status"]
                if "S" in v or dd == 2:
                    r |= v | {"F-safe through monomials of degree": dd}
                    break
        if "S" in r:
            on = r["S"]
            kern = tw.nullspace([[Fr(fs[i][c]) for i in on] for c in range(22)], len(on))
            r["kernel"] = len(kern)
            k = np.array([[float(x) for x in z] for z in kern]).T
            co = [Fr(float(x)).limit_denominator(10**6) for x in np.linalg.lstsq(k, np.array(r.pop("w")), rcond=None)[0]]
            w = [sum((c * z[i] for c, z in zip(co, kern, strict=True)), Fr(0)) for i in range(len(on))]
            assert not any(sum((x * Fr(fs[i][c]) for x, i in zip(w, on, strict=True)), Fr(0)) for c in range(22))
            r["exact positive D = 0 relation"] = all(x > 0 for x in w)
            r["lowest degree of an F source (charge and twist only), number of neutrals with one, not decided"] = source_degree(cm, on, ne)
            left, m = masses(cm, lab, on)
            hw = {k: v for k, v in left.items() if k[0] >= 0 and k[1] >= 0 and k[2] >= 0}
            r["highest weights (label: number, matched by S and S S, massless)"] = {" ".join(map(str, k)): v for k, v in hw.items()}
        r["s"] = round(time.time() - t0)
        res.append(r)
        print(json.dumps(r), flush=True)
        Path(out).write_text(json.dumps(res))


def final(vacfile, blocks, idx, out):
    """For vacua found by main: all exact rules on the top couplings, and whether their u^c and H are touched by any allowed mass term."""
    res = []
    vac, bl = json.loads(Path(vacfile).read_text()), json.loads(Path(blocks).read_text())
    for z in idx.split(","):
        r = vac[int(z)]
        b = next(x for x in bl if all(x[k] == r[k] for k in ("lattice", "plane", "roots", "a", "class", "kY")) and x["on"] == r["neutrals"])
        cm, _, _, lab = setup(b, stored=True)
        fs = cm.M.fields
        _, m = masses(cm, lab, r["S"])
        c = int(sum(x == (0, 1, 1, Fr(1, 6)) for x in lab) > sum(x == (1, 0, 1, Fr(1, 6)) for x in lab))
        sel = {n: [i for i, x in enumerate(lab) if x == t] for n, t in {"Q": (1 - c, c, 1, Fr(1, 6)), "u": (c - 1, -c, 0, Fr(-2, 3)), "H": (0, 0, -1, Fr(1, 2))}.items()}
        key = {q: i for i, q in enumerate(fs)}
        top = []
        for i, j in itertools.product(sel["Q"], sel["u"]):
            k = key.get(tuple(-p - q for p, q in zip(fs[i], fs[j], strict=True)))
            if k in sel["H"]:
                v = cm.rules([fs[i], fs[j], fs[k]])
                top.append({"Q u H": [i, j, k], "rules": v, "mass terms touching Q, u, H": [int(m[x].sum()) for x in (i, j, k)]})
        t = [sum(Fr(f[i]) for f in fs) for i in range(22)]
        x = {k: r[k] for k in ("lattice", "plane", "roots", "class", "kY")} | {"T = 0": not any(t), "top": top}
        x["top rank bound (matching of Q with u)"] = _rank([y["Q u H"] for y in top if y["rules"] == "pass"])
        res.append(x)
        print(json.dumps(x), flush=True)
        Path(out).write_text(json.dumps(res))


def _rank(tr):
    q, u = sorted({x[0] for x in tr}), sorted({x[1] for x in tr})
    if not tr:
        return 0
    m = np.zeros((len(q), len(u)), int)
    for x in tr:
        m[q.index(x[0]), u.index(x[1])] = 1
    r, c = linear_sum_assignment(-m)
    return int(m[r, c].sum())


def survey(hyperfile, out):
    """refine() for every hypercharge of a hyper file: does D = 0, hidden non-abelian factors included, still reach the Standard Model?"""
    res, last = json.loads(Path(out).read_text()) if Path(out).exists() else [], None
    done = {(b["lattice"], b["plane"], tuple(b["a"]), b["kY"], b["neutrals"]) for b in res}
    for row in json.loads(Path(hyperfile).read_text()):
        for c in row["classes"]:
            for y in c["Y"]:
                b = {k: row[k] for k in ("lattice", "plane", "roots", "a")} | {"class": c["class"], "kY": y["kY"], "Y": y["Y"], "top by rules": y["top by rules"]}
                k = (b["lattice"], b["plane"], tuple(b["a"]))
                if (*k, b["kY"], y["D = 0 leaves"][0]) in done:
                    continue
                cm, e, yy, lab = setup(b, last[1] if last and last[0] == k else None, stored=True)
                last = (k, cm)
                ne = [q for q, x in zip(cm.M.fields, lab, strict=True) if not any(x)]
                on, grp, log = refine(cm, e, yy, ne)
                b |= {"neutrals": len(ne), "torus D = 0 leaves": y["D = 0 leaves"][2:], "on": len(on), "full D = 0 leaves": grp, "hidden": log, "multiplets": pairs(cm, e, yy)}
                res.append(b)
                print({k: v for k, v in b.items() if k not in ("a", "Y")}, flush=True)
                Path(out).write_text(json.dumps(res))


if __name__ == "__main__":
    if sys.argv[1] in ("survey", "final"):
        {"survey": survey, "final": final}[sys.argv[1]](*sys.argv[2:])
    else:
        main(*sys.argv[1:])
