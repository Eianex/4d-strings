# ruff: noqa: E501
"""The structural test of unification for a content (task 551d-unify, second part): which extra pairs share mass monomials, and what the three couplings ask of their masses.

No vacuum, no coefficient: selection rules only (G, S, H, P, N of b565_second_terms.Content.rules), vevs from every component of every Standard Model singlet.
  terms   KEY OUT.json [TOTAL]          mass matrices of every pair type to total degree TOTAL (default 7): structural rank, entries, shared monomial lists
  table   TENSOR_TERMS.json.gz OUT.json the same analysis on a table of s551d_second.py (one character, complete hidden rules, to degree 10)
  require TERMS.json THR.json OUT.json  least miss with every pair between its floor and M_s (linear programme on the two-loop grid of s551d_checks), forced ratios kept or opened
  levers  JOINT.json THR.json OUT.json  at a stored point: miss with every pair as generated, and with one or two types freed (the rest as generated)
KEY is the content, with data/a2cubed_KEY_fields.json. THR.json: output of class_thresholds.py holding "formula KEY". Stops above 190 MB of private bytes.
"""

import gzip
import hashlib
import itertools
import json
import sys
from collections import Counter, defaultdict
from math import log, pi
from pathlib import Path

import b565_second_terms as bt
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

say = bt.say
MASK = bt.MASK
MASS = ("MQ", "Mu", "Md", "Me", "ML", "MW3", "Moctet")
TYPE = {"MQ": "Q", "Mu": "u", "Md": "d", "Me": "e", "ML": "L", "MW3": "W3", "Moctet": "octet"}


class Levels:
    """Multisets of 1, 2, 3 of the allowed vevs with a linear hash of their charges; 4 = 2 + 2 and 5 = 2 + 3 by lookup."""

    def __init__(self, c, f):
        self.f = np.array(f)
        h1 = c.hq[self.f]
        self.lev = {}
        for k in (1, 2, 3):
            t = np.array(list(itertools.combinations_with_replacement(range(len(f)), k)), dtype=np.int16)
            h = np.zeros(len(t), np.int64)
            for j in range(k):
                h += h1[t[:, j]]
            h &= MASK
            o = np.argsort(h, kind="stable")
            self.lev[k] = (t[o], h[o])
            bt.guard()

    def find(self, k, want):
        """Rows of level k with hash in `want` (array): (index into want, rows)."""
        t, h = self.lev[k]
        lo, hi = np.searchsorted(h, want, "left"), np.searchsorted(h, want, "right")
        cnt = hi - lo
        nz = np.flatnonzero(cnt)
        rep = np.repeat(nz, cnt[nz])
        off = np.arange(len(rep)) - np.repeat(np.cumsum(cnt[nz]) - cnt[nz], cnt[nz])
        return rep, t[lo[rep] + off]

    def solve(self, extra, k):
        extra = int(extra) & MASK
        if k <= 3:
            return self.find(k, np.array([(-extra) & MASK]))[1]
        ta, ha = self.lev[2]
        rep, tb = self.find(k - 2, (-(extra + ha)) & MASK)
        if not len(rep):
            return np.zeros((0, k), np.int16)
        return np.unique(np.sort(np.c_[ta[rep], tb], axis=1), axis=0)


def sig(monos):
    return hashlib.sha1(json.dumps(sorted(monos)).encode()).hexdigest()[:16] if monos else ""


def analyse(mats, degrees):
    """mats: {tensor: (rows, cols, {(i, j): [monomials as sorted tuples of states]}, symmetric)}. Structural rank by cumulative degree, shared lists."""
    out, groups = {}, defaultdict(list)
    for name, (rows, cols, ent, sym) in mats.items():
        n = min(len(rows), len(cols))
        rk = {}
        for d in degrees:
            m = np.zeros((len(rows), len(cols)), int)
            for (i, j), ms in ent.items():
                if any(len(t) + 2 <= d for t in ms):
                    m[i, j] = 1
                    if sym:
                        m[j, i] = 1
            rk[str(d)] = int((maximum_bipartite_matching(csr_matrix(m), perm_type="column") >= 0).sum()) if m.any() else 0
        first = Counter(min(len(t) + 2 for t in ms) for ms in ent.values() if ms)
        for (i, j), ms in ent.items():
            if ms:
                groups[sig(ms)].append((name, i, j, len(ms)))
        out[name] = {"type": TYPE[name], "multiplets (conjugate, type)": [len(rows), len(cols)], "pairs": n if not sym else len(rows), "structural rank by cumulative total degree": rk,
                     "pairs with no mass term to the top degree": (n if not sym else len(rows)) - rk[str(degrees[-1])], "entries with a term": int(sum(1 for ms in ent.values() if ms)), "entries by the degree of their first term": {str(k): v for k, v in sorted(first.items())},
                     "terms": int(sum(len(ms) for ms in ent.values()))}
    shared = [g for g in groups.values() if len({t[0] for t in g}) > 1]
    out["monomial lists shared by entries of different types"] = [{"entries (tensor, row, column)": [list(t[:3]) for t in g], "monomials in the list": g[0][3]} for g in sorted(shared, key=lambda g: -g[0][3])]
    one = {name: next(iter(ent.values())) for name, (rows, cols, ent, sym) in mats.items() if len(rows) == 1 and len(cols) == 1 and ent and next(iter(ent.values()))}
    ties = [[TYPE[a], TYPE[b]] for a, b in itertools.combinations(one, 2) if sig(one[a]) == sig(one[b])]
    out["forced ratios: pairs of types with one pair each and the same monomial list"] = ties
    same = Counter(sig(ms) for name, (rows, cols, ent, sym) in mats.items() for ms in ent.values() if ms)
    out["entries whose list is shared with another entry of any type"] = int(sum(v for v in same.values() if v > 1))
    return out


def terms(key, dest, total="7"):
    total = int(total)
    bt.FIELDS = f"a2cubed_{key}_fields.json"
    c = bt.Content()
    f = [i for k in c.by["1"] for i in c.mult[k]]
    say(key, "states", len(c.q), "neutral multiplets", len(c.by["1"]), "neutral states", len(f))
    lv = Levels(c, f)
    fa = np.array(f)
    mats, counts = {}, {}
    for name in MASS:
        op = bt.OPS[name]
        legs = [[(k, c.comp(k, *w)) for k in c.by[r]] for r, w in op]
        if not all(legs):
            continue
        sym = op[0][0] == op[1][0]
        ent, cnt = {}, Counter()
        for (i, (_, a)), (j, (_, b)) in itertools.product(enumerate(legs[0]), enumerate(legs[1])):
            if sym and i > j:
                continue
            extra = (int(c.hq[a]) + int(c.hq[b])) & MASK
            ms = []
            for k in range(1, total - 1):
                p = lv.solve(extra, k)
                if not len(p):
                    continue
                ok, _, _ = c.rules(np.c_[np.tile([a, b], (len(p), 1)), fa[p]])
                ms += [tuple(t) for t in np.sort(fa[p[ok]], axis=1).tolist()]
                cnt[k + 2] += int(ok.sum())
            ent[(i, j)] = ms
            bt.guard()
        mats[name] = ([list(k) for k, _ in legs[0]], [list(k) for k, _ in legs[1]], ent, sym)
        counts[name] = {str(k): v for k, v in sorted(cnt.items())}
        say(name, [len(x) for x in legs], counts[name])
    res = analyse(mats, list(range(3, total + 1)))
    names = Counter(c.name[k] for k in c.top)
    res |= {"content": key, "total degree": total, "vevs allowed": "every component of every Standard Model singlet; rules G, S, H, P, N; hidden-group invariance on full multiplets not imposed",
            "multiplets by type": dict(names), "multiplets of other types (Dynkin labels of colour, colour, weak; 6Y)": sorted({tuple(int(x) for x in c.sm[c.top[k]]) for k in c.top if c.name[k] == "?"}),
            "terms by tensor and total degree": counts, "first terms of the single entries": {n: sorted(next(iter(m[2].values())), key=len)[:3] for n, m in mats.items() if len(m[0]) == 1 and len(m[1]) == 1 and next(iter(m[2].values()))}}
    pairs = {}
    for name in MASS:
        if name in res:
            pairs[TYPE[name]] = res[name]["pairs"] - (1 if name == "ML" else 0)      # one H-L pair is the Higgs pair of the MSSM
    res["pairs by type"] = pairs
    b = np.array([11.0, 1.0, -3.0])
    import s551d_checks as ck

    for t, n in pairs.items():
        idx, num = ck.TYPES[t]
        b += n * num * np.array([idx[2], idx[1], idx[0]])
    res["b (Y, weak, colour) = MSSM (11, 1, -3) + the pairs"] = b.tolist()
    Path(dest).write_text(json.dumps(res, indent=1) + "\n", encoding="utf8", newline="\n")
    print(json.dumps({k: v for k, v in res.items() if k not in ("first terms of the single entries",)}, indent=1))


def table(path, dest):
    with gzip.open(path, "rt", encoding="utf8") as h:
        tt = json.load(h)
    mats = {}
    for name in MASS:
        if name not in tt["legs"]:
            continue
        legs = tt["legs"][name]
        shape = tuple(len(a) for a in legs)
        ent = defaultdict(list)
        for n, e, _k, _fl, row in tt["rows"]:
            if n == name:
                ent[tuple(int(t) for t in np.unravel_index(e, shape))].append(tuple(row))
        mats[name] = ([a[0] for a in legs[0]], [a[0] for a in legs[1]], dict(ent), name in ("MW3", "Moctet"))
    res = analyse(mats, list(range(3, 11)))
    res["source"] = "table of s551d_second.py tensors: the even neutral fields of one character, rules G, S, H, P, N (flagged terms included), to total degree 10; all parities of the legs"
    Path(dest).write_text(json.dumps(res, indent=1) + "\n", encoding="utf8", newline="\n")
    print(json.dumps(res, indent=1))


# ---------------------------------------------------------------- what the couplings ask
FLOOR = {"Q": 2500.0, "u": 2500.0, "d": 2500.0, "octet": 2500.0, "e": 1000.0, "L": 1000.0, "W3": 1000.0}


def require(terms_path, thr, dest, proxy="11.0"):
    import s551d_checks as ck

    tr = json.loads(Path(terms_path).read_text(encoding="utf8"))
    key = tr["content"]
    dl = json.loads(Path(thr).read_text(encoding="utf8"))[f"formula {key}"]["Delta/k"][:3]
    sh = np.array([dl[2] * 10 / 3, dl[1] * 2, dl[0] * 2]) / 4 / pi
    g = ck.base_grid(2) - sh                                             # (x, m_S, 3): Y, weak, colour
    pairs = {t: n for t, n in tr["pairs by type"].items() if n}
    ties = tr["forced ratios: pairs of types with one pair each and the same monomial list"]
    bvec = {t: ck.TYPES[t][1] * np.array([ck.TYPES[t][0][2], ck.TYPES[t][0][1], ck.TYPES[t][0][0]]) for t in pairs}
    i10 = int(np.argmin(np.abs(ck.XS - 10.0)))                          # x from 10 to 14 only: string coupling at most 1.12
    cells = [(a, min(a + 20, len(ck.XS) - 1)) for a in range(i10, len(ck.XS) - 1, 20)]
    jms = list(range(0, len(ck.FMS), 2))
    if len(ck.FMS) - 1 not in jms:
        jms.append(len(ck.FMS) - 1)

    def weight(lnm, e, lnms):
        return 2 / 3 * max(e - lnm, 0) + 1 / 3 * max(e - max(lnm, lnms), 0)

    def lp(i0, i1, jm, free, fixed):
        """Least miss in the cell of x and at this m_S: variables lambda, s_T of the free types, t."""
        e = float(ck.end_of((ck.XS[i0] + ck.XS[i1]) / 2))
        lnms = log(ck.FMS[jm])
        g0, g1 = g[i0, jm] + fixed(e, lnms), g[i1, jm] + fixed(e, lnms)                 # fixed: the change of F by the pairs held at given masses
        nv = 2 + len(free)
        cost = np.zeros(nv)
        cost[-1] = 1
        a_ub, b_ub = [], []
        for a in range(3):
            row = np.zeros(nv)
            row[0] = g1[a] - g0[a]
            for k, t in enumerate(free):
                row[1 + k] = -bvec[t][a] / 2 / pi
            for sgn in (1, -1):
                r = sgn * row
                r[-1] = -1
                a_ub.append(r)
                b_ub.append(-sgn * g0[a])
        bounds = [(0, 1), *((0, pairs[t] * weight(log(FLOOR[t]), e, lnms)) for t in free), (0, None)]
        r = linprog(cost, A_ub=np.array(a_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
        if not r.success:
            return 9e9, None
        x = ck.XS[i0] + r.x[0] * (ck.XS[i1] - ck.XS[i0])
        return float(r.fun), {"x": float(x), "log10 m_S": float(np.log10(ck.FMS[jm])), "sum of weights by type (s_T), and the mass if all pairs of the type were equal and above m_S, log10 GeV": {
            t: [float(r.x[1 + k]), float((e - r.x[1 + k] / pairs[t]) / log(10))] for k, t in enumerate(free)}}

    def best(free, fixed, jlist):
        out = (9e9, None)
        for jm in jlist:
            for i0, i1 in cells:
                v = lp(i0, i1, jm, free, fixed)
                if v[0] < out[0]:
                    out = v
        return out

    jp = [j for j in jms if np.log10(ck.FMS[j]) >= float(proxy) - 1e-9]
    res = {"content": key, "range of x": [10.0, 14.0], "pairs by type": pairs, "Delta_a / 4 pi (Y, weak, colour)": sh.tolist(), "forced ratios": ties, "m_S of the proton used as reference, log10 GeV": float(proxy),
           "one loop, per pair and per unit of ln(M_s / m) / 2 pi: D1 = F3 - F2, D2 = 0.3 FY - 0.5 F2": {t: [float(-(b[2] - b[1])), float(-(0.3 * b[0] - 0.5 * b[1]))] for t, b in bvec.items()}}
    ix = int(np.argmin(np.abs(ck.XS - 12.0)))
    res["D1, D2 of the MSSM alone with the thresholds, at x = 12, by log10 m_S"] = {f"{np.log10(ck.FMS[j]):.1f}": [float(g[ix, j, 2] - g[ix, j, 1]), float(0.3 * g[ix, j, 0] - 0.5 * g[ix, j, 1])] for j in jms}
    zero = lambda e, lnms: np.zeros(3)  # noqa: E731
    res["no pair at all (all at M_s): least miss, m_S free; m_S at least the reference"] = [best([], zero, jms)[0], best([], zero, jp)[0]]
    res["every pair free: least miss and an example, m_S free"] = best(list(pairs), zero, jms)
    res["every pair free: m_S at least the reference"] = best(list(pairs), zero, jp)
    tied = sorted({t for pr in ties for t in pr})
    if len(tied) == 2:
        a, b = tied
        free = [t for t in pairs if t not in tied]
        grid = np.arange(3.5, 17.76, 0.5)
        for label, fr in ((f"forced ratio {a} / {b}, the other pairs free", free), (f"forced ratio {a} / {b}, the other pairs held at M_s", [])):
            tab = {}
            for tag, jl in (("m_S free", jms), ("m_S at least the reference", jp)):
                m = np.full((len(grid), len(grid)), 9e9)
                for ia, la in enumerate(grid):
                    for ib, lb in enumerate(grid):
                        if abs(la - lb) > 8.01:
                            continue
                        fixed = lambda e, lnms, la=la, lb=lb: -(bvec[a] * weight(la * log(10), e, lnms) + bvec[b] * weight(lb * log(10), e, lnms)) / 2 / pi  # noqa: E731
                        m[ia, ib] = best(fr, fixed, jl)[0]
                    bt.guard()
                by_n = {}
                for nd in np.arange(0, 8.01, 0.5):
                    sel = np.abs(grid[:, None] - grid[None]) <= nd + 1e-9
                    k = np.unravel_index(np.argmin(np.where(sel, m, 9e9)), m.shape)
                    by_n[f"{nd:.1f}"] = [float(m[k]), float(grid[k[0]]), float(grid[k[1]])]
                ok = [float(k) for k, v in by_n.items() if v[0] <= 0.5]
                tab[tag] = {f"least miss with |log10({a} / {b})| at most N decades: N -> miss, log10 {a}, log10 {b}": by_n, "least N with miss at most 0.5": min(ok) if ok else None}
                la, lb = by_n["1.0"][1:]
                fixed = lambda e, lnms, la=la, lb=lb: -(bvec[a] * weight(la * log(10), e, lnms) + bvec[b] * weight(lb * log(10), e, lnms)) / 2 / pi  # noqa: E731
                tab[tag]["example at N = 1"] = best(fr, fixed, jl)
                say(key, label, tag, tab[tag]["least N with miss at most 0.5"], by_n["1.0"])
            res[label] = tab
    # which types are needed: least miss with one type removed from the levers (held at M_s)
    if True:
        res["least miss with one type held at M_s (m_S free; m_S at least the reference)"] = {t: [best([u for u in pairs if u != t], zero, jms)[0], best([u for u in pairs if u != t], zero, jp)[0]] for t in pairs}
    Path(dest).write_text(json.dumps(res, indent=1) + "\n", encoding="utf8", newline="\n")
    print(json.dumps(res, indent=1))


def levers(joint_path, thr, dest, key="551D40AD725A"):
    """At a stored point, per draw of the mass coefficients (file of s551d_unify.py joint): the miss with every pair as generated, the two conditions D1 and D2 by type,
    and the least miss when one or two types are freed between floor and M_s with all the others as generated. The octet and W3 move together (equal masses): lever "octet = W3"."""
    import itertools as it

    import s551d_checks as ck
    import s551d_thr_forces as tf

    dl = json.loads(Path(thr).read_text(encoding="utf8"))[f"formula {key}"]["Delta/k"][:3]
    g = ck.base_grid(2) - np.array([dl[2] * 10 / 3, dl[1] * 2, dl[0] * 2]) / 4 / pi
    i10 = int(np.argmin(np.abs(ck.XS - 10.0)))
    e = ck.end_of(ck.XS)[:, None]                                         # (x, 1)
    lnms = np.log(ck.FMS)[None]
    bv = {t: ck.TYPES[t][1] * np.array([ck.TYPES[t][0][2], ck.TYPES[t][0][1], ck.TYPES[t][0][0]]) for t in ("Q", "d", "e", "L", "W3", "octet")}
    bv["octet = W3"] = bv["octet"] + bv["W3"]
    members = {"Q": ("Q",), "d": ("d",), "e": ("e",), "L": ("L",), "octet = W3": ("octet", "W3")}
    jn = json.loads(Path(joint_path).read_text(encoding="utf8"))
    res = {"source": joint_path, "x from 10 to 14": True, "laws": {}}
    for law, per in jn["laws"].items():
        rows = []
        for d in per:
            pr = {t: np.array(d["pairs at the stored point"][t]) for t in bv if t in d["pairs at the stored point"]}
            jj = min(tf.jmin_of(d["stored point"]["need"]), len(ck.FMS) - 1)
            row = {"log10 masses as generated": {t: np.round(np.log10(m), 2).tolist() for t, m in pr.items()}}
            tot = ck.total(g, pr)
            for tag, sl in (("m_S free", slice(0, None)), ("m_S from the proton", slice(jj, None))):
                a = np.abs(tot[i10:, sl]).max(2)
                k = np.unravel_index(np.argmin(a), a.shape)
                f = tot[i10:, sl][k]
                row[f"as generated, {tag}: miss, x, log10 m_S, D1, D2"] = [float(a[k]), float(ck.XS[i10 + k[0]]), float(np.log10(ck.FMS[sl][k[1]])), float(f[2] - f[1]), float(0.3 * f[0] - 0.5 * f[1])]
            ix, jx = int(np.argmin(np.abs(ck.XS - 12.0))), jj
            byt = {}
            for t, m in pr.items():
                sh_ = ck.shift(t, np.log(m))[ix, jx]
                byt[t] = [float(sh_[2] - sh_[1]), float(0.3 * sh_[0] - 0.5 * sh_[1])]
            row["D1, D2 by type at x = 12, m_S from the proton"] = byt | {"MSSM with thresholds": [float(g[ix, jx, 2] - g[ix, jx, 1]), float(0.3 * g[ix, jx, 0] - 0.5 * g[ix, jx, 1])]}
            out = {}
            for combo in (*((a,) for a in members), *it.combinations(members, 2)):
                rest = {t: m for t, m in pr.items() if not any(t in members[c] for c in combo)}
                base = ck.total(g, rest)[i10:, jj:]                         # (x, m_S, 3)
                ee, ll = e[i10:], lnms[:, jj:]
                grids = []
                for c in combo:
                    n = len(pr[members[c][0]])
                    fl = log(FLOOR[members[c][0]] if c != "octet = W3" else 2500.0)
                    wmax = n * (2 / 3 * np.maximum(ee - fl, 0) + 1 / 3 * np.maximum(ee - np.maximum(fl, ll), 0))      # (x, m_S)
                    grids.append((np.linspace(0, 1, 121), wmax, bv[c]))
                if len(combo) == 1:
                    u, wm, b = grids[0]
                    f = base[:, :, None, :] - (u[None, None, :, None] * wm[:, :, None, None]) * b / 2 / pi
                    a = np.abs(f).max(3)
                else:
                    (u1, w1, b1), (u2, w2, b2) = grids
                    a = np.full(base.shape[:2] + (len(u1),), 9e9)
                    for uu in u2:
                        f = base[:, :, None, :] - (u1[None, None, :, None] * w1[:, :, None, None]) * b1 / 2 / pi - (uu * w2[:, :, None, None]) * b2 / 2 / pi
                        a = np.minimum(a, np.abs(f).max(3))
                out[" + ".join(combo)] = float(a.min())
                bt.guard()
            row["least miss with these levers free and the rest as generated, m_S from the proton"] = out
            rows.append(row)
        q3 = lambda z: [float(f"{t:.3g}") for t in np.quantile(np.array(z, float), [0.05, 0.5, 0.95])]  # noqa: E731
        res["laws"][law] = {"draws": len(rows), "as generated, m_S free: miss": q3([r["as generated, m_S free: miss, x, log10 m_S, D1, D2"][0] for r in rows]),
                            "as generated, m_S from the proton: miss": q3([r["as generated, m_S from the proton: miss, x, log10 m_S, D1, D2"][0] for r in rows]),
                            "D1, D2 by type at x = 12, m_S from the proton (median)": {t: np.median(np.array([r["D1, D2 by type at x = 12, m_S from the proton"][t] for r in rows]), 0).round(3).tolist() for t in rows[0]["D1, D2 by type at x = 12, m_S from the proton"]},
                            "least miss by levers (5 %, median, 95 %) and share at most 0.5": {c: [*q3([r["least miss with these levers free and the rest as generated, m_S from the proton"][c] for r in rows]),
                                                                                                float(np.mean([r["least miss with these levers free and the rest as generated, m_S from the proton"][c] <= 0.5 for r in rows]))] for c in rows[0]["least miss with these levers free and the rest as generated, m_S from the proton"]},
                            "log10 masses as generated, first draw": rows[0]["log10 masses as generated"], "rows": rows}
    Path(dest).write_text(json.dumps(res) + "\n", encoding="utf8", newline="\n")
    print(json.dumps({law: {k: v for k, v in r.items() if k != "rows"} for law, r in res["laws"].items()}, indent=1))


if __name__ == "__main__":
    {"terms": terms, "table": table, "require": require, "levers": levers}[sys.argv[1]](*sys.argv[2:])
