# ruff: noqa: E501
"""Check of the walked vacuum of 551D40AD725A of a2cubed-filters-91 @ 38d23f96 (task wide-tests, criteria C1 to C7 of the report).

From the other code: the point (a2cubed_filters_walks.json) and, through its class Model with the stored seed, the random coefficients of W; nothing else enters C1 to C7
except in the step to degree 7 (its Newton solver, no walk). Own: list of terms of W, F, D (Cartan and hidden roots), protection, masses, Yukawas, triplet exchange (functions of
wide_tests_filters.py) and one-loop forces. Units 1/sqrt(alpha') = 1.4e18 GeV.
Run: python FILE DEFINITIONS.json ROW:TORSION:ORDER WALKS.json NAME OUT.json KMAX DRAWS [DEGREE7 = 1]
"""

import itertools
import json
import sys
import time
from math import log, pi, sqrt

import a2cubed_check_models as cm
import a2cubed_filters_walk as wk
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np
import wide_tests_filters as wf
import wide_tests_protect as wp
from scipy.optimize import linprog

UNIT = 1.4e18


def tables3(st):
    """Tables for monomials with up to six vevs."""
    rt.Study.tables(st)
    n = len(st.v)
    x = np.array(list(itertools.combinations_with_replacement(range(n), 3)), np.int16).reshape(-1, 3)
    with np.errstate(over="ignore"):
        h = st.S[1][0]
        s = h[x[:, 0]] + h[x[:, 1]] + h[x[:, 2]]
    st.S.append((s, x))
    st.O.append(np.argsort(s, kind="stable"))


def superpotential(st, fields, kmax):
    """All terms with 3 to kmax of the neutral components `fields`: sorted tuples of positions."""
    st.set_vevs(fields)
    tables3(st)
    out, f = set(), st.f
    for n, (i, c) in enumerate(fields):
        q = f.mult[i]["high"][c]
        for m in st.monomials((i,), -q, kmax - 1, 2):
            t = tuple(sorted((n, *m)))
            if t in out:
                continue
            ids, cc = [fields[k][0] for k in t], [fields[k][1] for k in t]
            o = sorted(range(len(t)), key=lambda k: ids[k])
            if st.ten(tuple(ids[k] for k in o), tuple(cc[k] for k in o)) and f.rule_n(ids, [st.vq[k] for k in t]):
                out.add(t)
    return out


def gradient(terms, v):
    g = np.zeros(len(v), complex)
    for t, c in terms.items():
        for a in range(len(t)):
            g[t[a]] += c * np.prod([v[k] for k in (*t[:a], *t[a + 1 :])])
    return g


class Point(wf.Set):
    """wide_tests_filters.Set at given complex vevs instead of a D-flat point of the set."""

    def __init__(self, st, vevs, v, kmax, seed):
        self.st, self.f, self.kmax, self.size, self.seen = st, st.f, kmax, np.asarray(v), {}
        st.ten = rt.Tensors(st.f, seed)
        st.set_vevs(vevs)
        tables3(st)
        self.light = {t: self.null(t) for t in (wf.Q, wf.U, wf.D, wf.L, wf.E)}

    def mass(self, t):
        return self.tensor(t, rt.bar(t))[0]

    def null(self, t):
        return rt.null(self.mass(t)) if self.st.comps(rt.bar(t)) else np.eye(len(self.st.comps(t)))


def forces(m, most=2):
    """Least miss with 0 to `most` chosen copies; m = {type: masses in GeV}. One loop, no thresholds; a triplet is never below 1e16 GeV if chosen."""
    copies = [(t, x) for t, z in m.items() for x in z]
    out = {}
    for n in range(most + 1):
        best = (99.0, None)
        for c in {tuple(sorted((copies[i][0], i) for i in c)) for c in itertools.combinations(range(len(copies)), n)}:
            for susy, x0 in itertools.product((1e3, 3e3, 1e4), np.arange(5, 25, 0.5)):
                ms = 5.27e17 * sqrt(4 * pi / x0)
                ls = log(ms / susy)
                r = rt.INV - rt.SM * log(ms / rt.MZ) / 2 / pi - rt.SUSY * ls / 2 / pi - rt.K * x0
                for i, (t, x) in enumerate(copies):
                    if i not in [k for _, k in c]:
                        w = max(0.0, log(ms / max(x, 1e3)))
                        r = r - rt.db(t) / 2 / pi * (w if w <= ls else 2 / 3 * w + ls / 3)
                if n == 0:
                    best = min(best, (float(np.abs(r).max()), {"1/alpha_st": float(x0), "superpartners": susy}), key=lambda b: b[0])
                    continue
                a = np.stack([rt.db(t) / 2 / pi for t, _ in c], 1)
                cap = [(0, min(ls, log(ms / rt.floor(t, False)))) for t, _ in c]
                s = linprog(np.r_[np.zeros(n), 1], A_ub=np.r_[np.c_[a, -np.ones(3)], np.c_[-a, -np.ones(3)]], b_ub=np.r_[r, -r], bounds=[*cap, (0, None)], method="highs")
                if s.status == 0 and s.x[-1] < best[0] - 1e-9:
                    best = float(s.x[-1]), {"1/alpha_st": float(x0), "superpartners": susy, "chosen (GeV)": [f"{rt.name(t)} {ms * np.exp(-y):.1e} instead of {copies[i][1]:.1e}" for (t, i), y in zip(c, s.x, strict=False)]}
        out[n] = round(best[0], 2), best[1]
        if best[0] <= 0.5:
            break
    return out


def measure(st, vevs, v, hu, phase, kmax, seed):
    s = Point(st, vevs, v, kmax, seed)
    li, m = s.light, {}
    sv = lambda x: sorted((float(y) for y in np.linalg.svd(x, compute_uv=False)), reverse=True)  # noqa: E731
    for t in st.types():
        if t != wf.L and st.comps(rt.bar(t)):
            m[rt.name(t)] = sv(s.mass(t))
    H, L = st.comps(wf.H), st.comps(wf.L)
    hl = s.tensor(wf.H, wf.L)[0]
    a = [k for k, x in enumerate(H) if phase[x] == phase[hu]]
    b = [k for k, x in enumerate(L) if phase[x] == phase[hu]]                 # parity: the partners of H_u
    c, d = [k for k in range(len(H)) if k not in a], [k for k in range(len(L)) if k not in b]
    u, w, vh = np.linalg.svd(hl[np.ix_(a, b)])
    k = min(len(a), len(b)) - 1
    h_u, h_d = np.zeros(len(H), complex), np.zeros(len(L), complex)
    h_u[a], h_d[b] = u[:, k].conj(), vh[k].conj()
    lep = np.zeros((len(L), len(d) - len(c)), complex)
    ld = hl[np.ix_(c, d)]
    lep[d] = np.linalg.svd(ld)[2][len(c) :].conj().T if c else np.eye(len(d))
    m["L"] = sorted([*map(float, w[:k]), *(sv(ld) if c else [])], reverse=True)
    out = {"masses": m, "mu": float(w[k]), "weight of the cubic H_u in the light one": float(abs(h_u[H.index(hu)]) ** 2), "light Q, u, d, L, e": [li[t].shape[1] for t in (wf.Q, wf.U, wf.D)] + [lep.shape[1], li[wf.E].shape[1]]}
    up, qdl, lle = s.tensor(wf.Q, wf.U, wf.H)[0], s.tensor(wf.Q, wf.D, wf.L)[0], s.tensor(wf.L, wf.L, wf.E)[0]
    lle = wf.odd(lle, 0)
    out["up"] = sv(wf.project(up, li[wf.Q], li[wf.U]) @ h_u)
    out["down"] = sv(wf.project(qdl, li[wf.Q], li[wf.D]) @ h_d)
    out["lepton"] = sv(np.einsum("ijk,ia,j,kb->ab", lle, lep, h_d, li[wf.E]))
    md = s.mass(wf.D)                                                         # rows d, columns the anti-d triplets
    x, w, vh = np.linalg.svd(md)
    k = int((w > 1e-10 * w[0]).sum())
    inv = vh[:k].conj().T @ np.diag(1 / w[:k]) @ x[:, :k].conj().T
    qqt, qld = s.tensor(wf.Q, wf.Q, wf.T)[0], s.tensor(wf.Q, wf.L, wf.D)[0]
    uet, udd = s.tensor(wf.U, wf.E, wf.T)[0], wf.odd(s.tensor(wf.U, wf.D, wf.D)[0], 1)
    out["udd, QLd, LLe of the light fields"] = [float(np.abs(z).max()) for z in (wf.project(udd, li[wf.U], li[wf.D], li[wf.D]), wf.project(qld, li[wf.Q], lep, li[wf.D]), wf.project(lle, lep, lep, li[wf.E]))]
    c1 = np.einsum("ijt,td,kld->ijkl", wf.project(qqt, li[wf.Q], li[wf.Q], None), inv, wf.project(qld, li[wf.Q], lep, None))
    c2 = np.einsum("iet,td,jkd->iejk", wf.project(uet, li[wf.U], li[wf.E], None), inv, wf.project(udd, li[wf.U], li[wf.D], None))
    out["triplet exchange, largest QQQL, uude"] = [float(np.abs(z).max()) for z in (c1, c2)]
    s.kmax = 2
    q4 = wf.project(s.tensor(wf.Q, wf.Q, wf.Q, wf.L)[0], li[wf.Q], li[wf.Q], li[wf.Q], lep)
    u4 = wf.project(s.tensor(wf.U, wf.U, wf.D, wf.E)[0], li[wf.U], li[wf.U], li[wf.D], li[wf.E])
    out["direct, up to 2 vevs, largest QQQL, uude"] = [float(np.abs(z).max()) for z in (q4, u4)]
    return out


def median(rows):
    a = rows[0]
    if isinstance(a, dict):
        return {k: median([r[k] for r in rows]) for k in a}
    if isinstance(a, list):
        return [median([r[k] for r in rows]) for k in range(len(a))]
    return float(f"{np.median(rows):.2g}")


def all_measures(st, fields, v, hu, phase, kmax, draws, cut=1e-9):
    on = [k for k in range(len(v)) if abs(v[k]) > cut]
    rows = []
    for d in range(draws):
        t0 = time.time()
        rows.append(measure(st, [fields[k] for k in on], v[on], hu, phase, kmax, d))
        print("  draw", d, round(time.time() - t0), "s", round(cm.memory()), "MB", json.dumps(median([rows[-1]])), flush=True)
    r = median(rows)
    gev = {next(t for t in st.types() if rt.name(t) == n): [x * UNIT for x in z] for n, z in r["masses"].items()}
    r["forces"] = forces(gev)
    return r


def main(defs, model, walks, name, out, kmax, draws, seven=1):
    q = json.load(open(walks, encoding="utf8"))[name]
    row, tor, o = map(int, model.split(":"))
    st = rt.Study(rf.load(defs, row, o, tor))
    st.content()
    st.up()
    cov = wp.Cover(st)
    m = wk.Model(q["key"], 2, np.array(q["chi"]), 1, 0, q["degree of W"], q["KM"], q["seed"], 1e16)
    fields = [tuple(map(int, a)) for a, _ in m.even]
    val = {tuple(k): int(m.val[i]) for k, i in m.v.c.top.items()}
    phase = {c: val[c] for t in (wf.H, wf.L) for c in st.comps(t)}
    v = np.zeros(len(fields), complex)
    for a, z in zip(q["on"], q["v"], strict=True):
        v[fields.index(tuple(a))] = complex(*z)
    res = {"point": name, "even neutral components": len(fields), "all neutral components": len(cov.vev), "largest |v|": float(abs(v).max()), "vevs above 1e-1, 1e-3, 1e-6, 1e-9": [int((abs(v) > c).sum()) for c in (1e-1, 1e-3, 1e-6, 1e-9)]}
    # C1
    theirs = {}
    for k, t in m.t.items():
        for a, c in zip(t.tolist(), m.w[k], strict=True):
            theirs[tuple(sorted(a))] = theirs.get(tuple(sorted(a)), 0) + c
    mine = superpotential(st, fields, q["degree of W"])
    res["C1 terms of W"] = {"mine": len(mine), "theirs": len(theirs), "only mine": len(mine - set(theirs)), "only theirs": len(set(theirs) - mine), "examples": [sorted(mine - set(theirs))[:4], sorted(set(theirs) - mine)[:4]]}
    common = {t: theirs.get(t, 1.0) for t in mine}
    res["C1 largest |F| over all even components (my terms, their coefficients; 1 where they have none)"] = float(abs(gradient(common, v)).max())
    # C2
    at = [cov.vev.index(f) for f in fields]
    x = cov.q[at].astype(float)
    d = (abs(v) ** 2 @ x + cov.t.astype(float) / 48 / pi**2) / np.abs(x).max()
    res["C2 largest |D|, Cartan"] = float(abs(d).max())
    f, off, act = st.f, 0.0, 0
    hid = [r for r in f.roots if max(abs(f.lat.ip(r, s)) for s in f.sm) < 1e-3]
    for r in hid:
        z = sum((v[a].conj() * v[b] for a, b in itertools.product(range(len(fields)), repeat=2) if fields[a][0] == fields[b][0] and a != b and np.array_equal(f.mult[fields[a][0]]["high"][fields[a][1]] - f.mult[fields[b][0]]["high"][fields[b][1]], r)), 0)
        off, act = max(off, abs(z)), act + any(fields[a][0] == fields[b][0] and a != b and np.array_equal(f.mult[fields[a][0]]["high"][fields[a][1]] - f.mult[fields[b][0]]["high"][fields[b][1]], r) for a, b in itertools.product(range(len(fields)), repeat=2))
    res["C2 hidden roots, those that join two even components, largest |D|"] = [len(hid), act, float(off)]
    on = [k for k in range(len(v)) if abs(v[k]) > 1e-9]
    res["left (Cartan)"] = int(np.linalg.matrix_rank(x / np.abs(x).max()) - np.linalg.matrix_rank(x[on] / np.abs(x).max()))
    c = x / np.abs(x).max()
    s = linprog(np.r_[np.zeros(len(v)), 1], A_eq=np.c_[c.T, np.zeros(c.shape[1])], b_eq=-cov.t.astype(float) / 48 / pi**2 / np.abs(x).max(), A_ub=np.c_[np.eye(len(v)), -np.ones(len(v))], b_ub=np.zeros(len(v)), bounds=(0, None), method="highs")
    res["least possible largest |v| with D = 0"] = float(sqrt(s.x[-1])) if s.status == 0 else None
    # C3
    st.ten = rt.Tensors(st.f, 0)
    cubic = {}
    st.set_vevs([fields[0]])
    st.tables()
    one = Point.__new__(Point)
    one.st, one.f, one.kmax, one.size, one.seen = st, st.f, 0, np.ones(1), {}
    for h in st.comps(wf.H):
        cubic[h] = max(abs(one.value((a, b, h))[0]) for a in st.comps(wf.Q) for b in st.comps(wf.U))
    hu = max(cubic, key=cubic.get)
    res["cubic Q u H_u of each H"] = {str(tuple(map(int, h))): round(float(z), 2) for h, z in cubic.items()}
    mates = [y for y in st.comps(wf.L) if phase[y] == phase[hu]]
    mu = lambda h: wp.charges(st, [h]) + wp.charges(st, mates)  # noqa: E731
    cov.mu = mu
    res["C3 exact covector for the vevs above 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1"] = [cov.certificate(hu, [at[k] for k in range(len(v)) if abs(v[k]) > c]) is not None for c in (1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1)]
    print(json.dumps(res), flush=True)
    res["at the point"] = all_measures(st, fields, v, hu, phase, int(kmax), int(draws))
    print(json.dumps(res["at the point"]), flush=True)
    # the trace of the other code counts the zero weight of the octet once instead of twice: the vector of the Fayet-Iliopoulos term is repaired here
    lab = {tuple(k): i for k, i in m.v.c.neutral}
    basis = np.linalg.lstsq(cov.q.astype(float), np.array([m.v.c.a[lab[tuple(map(int, f))]] for f in cov.vev]), rcond=None)[0]
    tr = cov.t.astype(float) @ basis
    octet = next(m.v.c.a[i] for k, i in m.v.c.top.items() if m.v.c.name[k] == "octet")
    res["C2 trace: mine minus theirs, distance to one component of the octet; relative size"] = [float(abs(tr - m.v.c.t - octet).max()), float(np.linalg.norm(tr - m.v.c.t) / np.linalg.norm(tr))]
    a, w = m.v.c.a[[i for _, i in m.even]], v
    for deg in (q["degree of W"], q["degree of W"] + 1)[: 1 + int(seven)]:
        b = wk.Model(q["key"], 2, np.array(q["chi"]), 1, 0, deg, 2, q["seed"], 1e16)
        assert all(np.allclose(b.w[k], m.w[k]) for k in m.w)
        b.a, b.b = a.T, -tr / 48 / pi**2
        b.on, b.n = [fields.index(tuple(z)) for z in q["on"]], len(q["on"])
        old = v if deg == q["degree of W"] else w
        y = np.r_[old[b.on].real, old[b.on].imag]
        r7 = {"terms of the last degree": len(b.t[deg]), "V before solving again": float((b.eq(y)[0] ** 2).sum())}
        y, V = b.newton(y, 80)
        w = np.zeros(len(fields), complex)
        w[b.on] = y[: b.n] + 1j * y[b.n :]
        r7 |= {"V": V, "largest shift of |v|": float(abs(abs(w) - abs(old)).max()), "largest |v|": float(abs(w).max()), "largest |D| (own charges)": float(abs((abs(w) ** 2 @ x + cov.t.astype(float) / 48 / pi**2) / np.abs(x).max()).max()),
               "exact covector above 1e-8, 1e-4, 1e-2": [cov.certificate(hu, [at[k] for k in range(len(w)) if abs(w[k]) > c]) is not None for c in (1e-8, 1e-4, 1e-2)]}
        print(json.dumps(r7), flush=True)
        if V < 1e-16:
            r7 |= all_measures(st, fields, w, hu, phase, int(kmax), int(draws))
        res[f"repaired trace, W to degree {deg}, solved again from the point"] = r7
        print(json.dumps(r7), flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        fo.write(json.dumps(res, indent=0, default=lambda x: x.item()) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
