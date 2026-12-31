# ruff: noqa: E501, E741
r"""build-heavyone: can one neutral value give mass to one family whose Q is a hidden triplet?  (report build-heavyone.md, R17189 to R17196, R17237 to R17246)

  rows     the eight rows of build-triplet: do light neutral fields join both copies of colour and both copies of the weak force, reading by reading; crossed with the D = 0 list of core_level2
  classes  the stored readings with D = 0: distinct signatures; hidden type of Q; is the force that repeats Q touched by a value; forces with charge Y that no value touches
  orders   one reading of each signature: least number of values in Q u Hu and Q d Hd, by charge and by the whole right rule (sixth_susy_orders.REACH)
  masses   signature 5: up masses with one value, for the Higgs directions that stay massless at the stored point (closed numbers, signs from gauge invariance)
  one      signature 5: can that value point along one family index with D = F = 0?
Input DIR: three.pkl, scan.pkl, vac.pkl (core_441_writings.py three, core_level2_scan.py, core_level2_vacuum.py).  No new scan, no fit.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python build_heavyone.py rows | classes | orders | masses | one  DIR [signature | row]
"""
import pickle
import sys
from collections import Counter
from fractions import Fraction

import numpy as np
from core_families import name
from core_families_states import sm_labels
from core_level2_orders import load, neutral_on
from core_level2_scan import components, components_L, tables
from core_level2_signs import Signed
from mpmath import gamma, mpf, rgamma
from scipy.optimize import Bounds, LinearConstraint, milp
from sixth_susy_engine import cubics
from sixth_susy_orders import REACH

ROWS = (145, 146, 289, 344, 354, 355, 366, 394)


def read(d, *names):
    return [pickle.load(open(f"{d}/{n}.pkl", "rb")) for n in names]


def rows(d):
    three, scan, vac = read(d, "three", "scan", "vac")
    ok = {(v["n"], v["r"]) for v in vac if v["D"][0] < 1e-12}
    for r in three:
        if r["n"] not in ROWS:
            continue
        c = Counter()
        for k in r["kinds"]:
            q = k["irreps"]
            a = sorted((q.get((0, 1, 1, 1), 0), q.get((1, 0, 1, -1), 0)))
            if k["exact"] and tuple(k["levels"][:2]) == (2, 2):
                c["three Q, no mirror" if a == [0, 3] else "with Q mirrors", "joined: " + {(0, 0): "neither", (1, 0): "colour only", (0, 1): "weak only", (1, 1): "BOTH"}[tuple(int(x > 0) for x in k["locks"])]] += 1
        s = [k for k in next(x for x in scan if x["n"] == r["n"])["kinds"] if k["exact"]]
        print("   row", r["n"], dict(c), "| readings with both joined in the scan:", len(s), "with D = 0:", sum((r["n"], i) in ok for i in range(len(s))), [(k["fields"].get("Q", 0), k["fields"].get("Qb", 0)) for k in s])


def signatures(d):
    scan, vac = read(d, "scan", "vac")
    at, out = {r["n"]: r for r in scan}, {}
    for v in vac:
        if v["D"][0] < 1e-12:
            o = [k for k in at[v["n"]]["kinds"] if k["exact"]][v["r"]]
            f = o["fields"]
            sig = tuple(f.get(x, 0) for x in ("Q", "Qb", "u", "ub", "d", "db", "e", "eb", "L", "Lb"))
            out.setdefault(sig, []).append((v, o, at[v["n"]]))
    return out


def setup(v, o, row):
    S, ch, M = load(row)
    A, B, W, g = o["read"]
    lab = sm_labels(M.P, A, B, W)
    z = (v.get("D and F") or v["D"])[2]
    return S, M, lab, components(lab, g), [i for i, w in enumerate(lab) if w == (0, 0, 0, 0)], [i for i in range(len(z)) if abs(z[i]) > 1e-6], (A, B, W, g)


def classes(d):
    for j, (sig, L) in enumerate(signatures(d).items()):
        print(f"   signature {j}: (Q Qb u ub d db e eb L Lb) = {sig}; rows {[(v['n'], v['r']) for v, _, _ in L]}; F = 0 at cubic order: {sum('D and F' in v and v['D and F'][0] < 1e-12 for v, _, _ in L)} of {len(L)}")
        for v, o, row in L[:1]:
            S, M, lab, c, zero, on, (A, B, W, _) = setup(v, o, row)
            sm = [x for x in S.fac if any(abs(np.linalg.norm(np.linalg.pinv(x) @ (x @ a[0]))) > 1e-6 for a in A)]
            cu, no = [i for i, x in enumerate(S.fac) if any(x is y for y in sm)], []
            roots = [r for r in S.roots()]
            wk = [i for i, x in enumerate(S.fac) if any(np.linalg.norm(np.linalg.pinv(x) @ (x @ b)) > 1e-6 for b in B)]
            Q = [i for i in c["Q"]]
            rep = {}
            for i, x in enumerate(S.fac):                                  # factor that turns one Q into another
                keys = {tuple(np.round(24 * r).astype(int)) for r in x}
                rep[i] = sum(tuple(np.round(24 * (M.P[a] - M.P[b])).astype(int)) in keys for a in Q for b in Q if a != b)
            fam = {i: n for i, n in rep.items() if n}
            touch = lambda i: any(np.abs(S.fac[i] @ M.P[k]).max() > .5 for k in on)  # noqa: E731, B023
            can = lambda i: any(np.abs(S.fac[i] @ M.P[k]).max() > .5 for k in zero)  # noqa: E731, B023
            for i, x in enumerate(S.fac):
                if np.abs(x @ W).max() > 1e-6 and i not in cu and i not in wk:
                    no.append((f"{name(x)}#{i}", "steps of Y on its roots", sorted({round(float(r @ W), 3) for r in x}), "touched by a value:", touch(i), "by any neutral field:", can(i)))
            print("      colour in", cu, "weak in", wk, "; forces that turn one Q into another:", {f"{name(S.fac[i])}#{i}": ("touched" if touch(i) else "NOT touched") for i in fam}, "; other factors that carry Y:", no, "; roots", len(roots))


def tag(S, p):
    """factors felt, 3 or 3b (or both signs of a doublet) by the triality of the weight; orientation is the one of the stored simple roots"""
    out = []
    for i, x in enumerate(S.fac):
        q = np.linalg.pinv(x) @ (x @ p)
        l2 = float(q @ q)
        if l2 < 1e-6:
            continue
        nm = name(x)
        if nm == "SU(3)" and abs(l2 - 2 / 3) < 1e-6:
            a = x[0]
            b = next(r for r in x if round(float(r @ a)) == -1)
            w = (round(float(q @ a)), round(float(q @ b)))
            out.append(("3" if w in ((1, 0), (-1, 1), (0, -1)) else "3b") + f"#{i}")
        else:
            out.append({"SU(2)": "2", "SU(6)": "20" if abs(l2 - 1.5) < 1e-6 else "6"}.get(nm, nm + f":{l2:.2f}") + f"#{i}")
    return " ".join(out)


def orders(d, which=None):
    """n = 0, 1, 2, 3 values, every field allowed by D = 0 of the commuting charges: charges by exact whole numbers, then the right rule; complete list"""
    mix = np.random.default_rng(7).integers(1, 2**31, size=24)
    for j, L in enumerate(signatures(d).values()):
        if which is not None and j != int(which):
            continue
        v, o, row = L[0]
        S, M, lab, c, zero, on, (_, _, _, g) = setup(v, o, row)
        down = [i for i, z in enumerate(lab) if z == tuple(int(a) for a in components_L(g))]
        may = np.array(neutral_on(M.P, zero) or [])
        X = np.round(72 * M.X).astype(np.int64)
        Z = X[:, :24] @ mix
        print(f"   signature {j}, row {row['n']} reading {v['r']}: neutral {len(zero)}, allowed by D = 0 of the commuting charges {len(may)}, on at the stored point {len(on)}")
        fams = [i for i, x in enumerate(S.fac) if any(tuple(np.round(24 * (M.P[a] - M.P[b])).astype(int)) in {tuple(np.round(24 * r).astype(int)) for r in x} for a in c["Q"] for b in c["Q"] if a != b)]
        z = (v.get("D and F") or v["D"])[2]
        for f in fams:
            t = Counter(next((w for w in tag(S, M.P[k]).split() if w.endswith(f"#{f}")), "-") for k in may)
            ks = [k for k in on if np.abs(S.fac[f] @ M.P[k]).max() > .5]
            G = Counter()
            for k in ks:
                q = np.linalg.pinv(S.fac[f]) @ (S.fac[f] @ M.P[k])
                G[tag(S, M.P[k]).split(f"#{f}")[0].split()[-1], tuple(np.round(q * 24).astype(int))] += abs(z[k])**2
            print(f"      family force #{f}: Q is {sorted({w for a in c['Q'] for w in tag(S, M.P[a]).split() if w.endswith(f'#{f}')})}, neutral fields {dict(t)}; |value|^2 on each hidden index at the stored point:", sorted((k[0], round(float(x), 3)) for k, x in G.items()))
        two = {}
        for a in range(len(may)):
            for b in range(a, len(may)):
                two.setdefault(int(Z[may[a]] + Z[may[b]]), []).append((may[a], may[b]))
        one = {}
        for a in may:
            one.setdefault(int(Z[a]), []).append((a,))
        # the set of values is whole under every force, so one member of each hidden multiplet of Q is enough; all Q are kept for safety when few
        for x, H in (("u", c["H"]), ("d", down)):
            for n in range(4):
                got, ch = [], 0
                for q in c["Q"]:
                    for k in c[x]:
                        for h in H:
                            w = -int(Z[q] + Z[k] + Z[h])
                            pool = [()] if n == 0 and w == 0 else one.get(w, []) if n == 1 else two.get(w, []) if n == 2 else [(a, *y) for a in may for y in two.get(w - int(Z[a]), []) if a <= y[0]] if n == 3 else []
                            for y in pool:
                                t = X[[q, k, h, *y]].sum(0)
                                assert not t[:24].any()
                                ch += 1
                                if REACH.ok(t[24:32], t[32:]):
                                    got.append((q, k, h, *y))
                print(f"      Q {x} Higgs with {n} values: allowed by charge {ch}, also by the right rule {len(got)}")
                if got:
                    kinds = Counter((tag(S, M.P[t[1]]), tag(S, M.P[t[2]]), " x ".join(sorted(tag(S, M.P[k]) for k in t[3:])), all(k in on for k in t[3:])) for t in got)
                    print("         Q:", sorted({tag(S, M.P[t[0]]) for t in got}))
                    if n == 1:                                         # one Higgs component and one value: which (Q, u) entries
                        E = {}
                        for t in got:
                            E.setdefault((t[2], t[3]), set()).add(t[:2])
                        pat = Counter((tag(S, M.P[k[0]]), tag(S, M.P[k[1]]), len(e), len({a for a, _ in e}), len({b for _, b in e}), k[1] in on) for k, e in E.items())
                        for k, m in sorted(pat.items()):
                            print(f"         one Higgs {k[0]} with one value {k[1]}: {k[2]} entries, {k[3]} Q and {k[4]} {x} ({m} pairs; value on at the stored point: {k[5]})")
                    for k, m in kinds.most_common(12):
                        print(f"         {m:5d}  {x} {k[0]} | Higgs {k[1]} | values {k[2]} | all on at the stored point: {k[3]}")
                    break
            print(end="", flush=True)


def number(M, q, u, h, s):
    """Closed four-field number G of build-mix (without pi) for fermions q, u: product of Gamma functions of the exponents"""
    f = lambda x: Fraction(float(x)).limit_denominator(36)  # noqa: E731
    H, k = M.h, M.k
    l = [f(M.P[q] @ M.P[u]), f(M.P[q] @ M.P[h])]
    r = [f(k[q] @ k[u] + (H[q] - .5) @ (H[u] - .5) - .75), f(k[q] @ k[h] + (H[q] - .5) @ H[h] - .5)]
    v = 1.
    for a, b in zip([*l, -2 - sum(l)], [*r, -2 - sum(r)], strict=True):
        v *= float(gamma(1 + mpf(a.numerator) / a.denominator) * rgamma(-mpf(b.numerator) / b.denominator))
    return v


def masses(d, n):
    """Signature 5, row n: up masses with one value at the stored D = F = 0 point, for the Higgs directions left massless by the cubic terms.
    Size of every entry from the closed number, relative signs from E_root W = 0; common weight c of the picture change left out."""
    v, o, row = next(x for x in list(signatures(d).values())[5] if x[0]["n"] == int(n))
    S, M, lab, c, zero, on, (A, B, W, g) = setup(v, o, row)
    z, X = v["D and F"][2], np.round(72 * M.X).astype(np.int64)
    Z = Signed(S, M, cubics(load(row)[1]))
    down = [i for i, w in enumerate(lab) if w == tuple(int(a) for a in components_L(g))]
    downb = [i for i, w in enumerate(lab) if w == tuple(-int(a) for a in components_L(g))]
    T = tables(None, Z.cu)

    def light(a, b):
        m = np.array([[sum(Z.sign[t] * z[l] for l, t in T.get((x, y), [])) for y in b] for x in a], complex)
        w, V = np.linalg.eigh((m @ m.conj().T).conj())
        return V[:, w < 1e-12]
    KH, KD = light(c["H"], c["Hb"]), light(down, downb)
    keep = {f: light(c[f], c[f + "b"]).shape[1] for f in "ud"}
    where = lambda idx, K: {t: round(float(sum((np.abs(K[i])**2).sum() for i, a in enumerate(idx) if tag(S, M.P[a]) == t)), 3) for t in sorted({tag(S, M.P[a]) for a in idx})}  # noqa: E731
    print(f"   row {n} reading {v['r']}: V = {v['D and F'][0]:.1e}; dimension broken, left {v['D and F'][1]}; forces no value touches {v.get('whole')}; light u, d {keep}")
    print("      massless up Higgs", KH.shape[1], where(c["H"], KH), "\n      massless down Higgs", KD.shape[1], where(down, KD))
    fam = next(i for i, x in enumerate(S.fac) if tag(S, M.P[c["Q"][0]]).split()[0] == f"3#{i}")
    sv = [k for k in on if f"3b#{fam}" in tag(S, M.P[k]).split()]
    size = float(np.sqrt(sum(abs(z[k])**2 for k in sv)))
    move = [{int(a): (int(b), int(e)) for a, b, e in m} for m in Z.move]

    def orbit(seed):
        s, todo = set(seed), list(seed)
        while todo:
            i = todo.pop()
            for m in move:
                if i in m and m[i][0] not in s:
                    s.add(m[i][0])
                    todo.append(m[i][0])
        return sorted(s)
    R = lambda i: tuple(X[i, 24:])  # noqa: E731
    at = {}
    for s in orbit(sv):
        at.setdefault(tuple(X[s, :24]), []).append(s)
    Hs = [h for h in c["H"] if f"3#{fam}" in tag(S, M.P[h]).split()]
    blocks = {}
    u1 = R(c["u"][0])                                                      # one of the two equal copies of u
    for q in orbit(c["Q"]):
        for u in (x for x in orbit(c["u"]) if R(x) == u1):
            for h in orbit(Hs):
                for s in at.get(tuple(-(X[q] + X[u] + X[h])[:24]), []):
                    t = X[[q, u, h, s]].sum(0)
                    if REACH.ok(t[24:32], t[32:]):
                        blocks.setdefault(R(h), []).append((q, u, h, s))
    back = [{b: (a, e) for a, (b, e) in m.items()} for m in move]
    for ts in blocks.values():
        eqs = {}
        for i, t in enumerate(ts):
            for m, bk in enumerate(back):
                for p in range(4):
                    if t[p] in bk:
                        a, e = bk[t[p]]
                        x = eqs.setdefault((m, *t[:p], a, *t[p + 1:]), {})
                        x[i] = x.get(i, 0) + e
        E = np.zeros((len(ts), len(ts)))
        for x in eqs.values():
            for i, a in x.items():
                for j, b in x.items():
                    E[i, j] += a * b
        w, V = np.linalg.eigh(E)
        N, G = V[:, w < 1e-8], np.array([number(M, *t) for t in ts])
        two = [next(i for i, a in enumerate(G) if abs(abs(a) - b) < 1e-3) for b in (9.7558, 6.5039)]
        fit = []
        for e in (1, -1):
            y = N @ np.linalg.lstsq(N[two], np.array([1, e]) * np.abs(G[two]), rcond=None)[0]
            fit.append((np.abs(np.abs(y) - np.abs(G)).max(), e, y))
        err, e, y = min(fit, key=lambda x: x[0])
        us = [u for u in c["u"] if R(u) == u1]
        F = np.zeros((3, len(us), len(c["H"])), complex)
        for t, a in zip(ts, y, strict=True):
            if t[0] in c["Q"] and t[1] in us and t[2] in c["H"]:
                F[c["Q"].index(t[0]), us.index(t[1]), c["H"].index(t[2])] += a * z[t[3]] / size
        F = np.einsum("quh,hk->quk", F, KH)
        _, w, vh = np.linalg.svd(F.reshape(-1, F.shape[2]), full_matrices=False)
        F = np.einsum("quk,jk->quj", F, vh[w > 1e-6].conj())
        # trace part: F = 9.756 S h - 6.504 (h S) 1; the trace is a linear function of h
        i0 = {}
        for t, a in zip(ts, y, strict=True):                               # sign that pairs Q number i with its own u
            if abs(abs(a) - 6.5039) < 1e-3 and t[0] in c["Q"] and t[1] in us:
                i0[c["Q"].index(t[0])] = us.index(t[1])
        best = None
        for s1 in (1, -1):
            for s2 in (1, -1):
                tr = F[0, i0[0]] + s1 * F[1, i0[1]] + s2 * F[2, i0[2]]
                _, _, V = np.linalg.svd(tr[None])
                m = [np.linalg.svd(F @ x.conj())[1] for x in V]
                if best is None or max(a[1] for a in m[1:]) < best[0]:
                    best = max(a[1] for a in m[1:]), m
        print(f"      terms {len(ts)}, invariants {N.shape[1]}, sizes {dict(Counter(np.round(np.abs(G), 4).tolist()))}, fit error {err:.0e}; massless Higgs directions that couple {F.shape[2]}; masses / (c g |S| h / M_P), |S| = all values with index 3b:", [np.round(a, 3).tolist() for a in best[1]])
        a, b, p, q = np.meshgrid(np.linspace(0, np.pi / 2, 13), np.linspace(0, np.pi / 2, 13), np.arange(12) * np.pi / 6, np.arange(12) * np.pi / 6, indexing="ij")
        hs = np.array([np.cos(a), np.sin(a) * np.cos(b) * np.exp(1j * p), np.sin(a) * np.sin(b) * np.exp(1j * q)]).reshape(3, -1)
        wt = (np.sin(a)**3 * np.cos(a) * np.sin(2 * b)).ravel()               # uniform measure on the directions of the massless Higgs
        m = np.linalg.svd(np.einsum("quj,jn->nqu", F, hs), compute_uv=False)
        r = m[:, 1] / m[:, 0]
        o_ = np.argsort(r)
        print(f"         fixed grid of all directions: largest mass {m[:, 0].min():.2f} to {m[:, 0].max():.2f}; second / first: median {r[o_][np.searchsorted(np.cumsum(wt[o_]), wt.sum() / 2)]:.2f}; share of directions below 0.1 and 0.3: {(wt * (r < .1)).sum() / wt.sum():.4f}, {(wt * (r < .3)).sum() / wt.sum():.4f}")
    for f, H, K in (("u", c["H"], KH), ("d", down, KD)):                      # which massless Higgs couples with no or one value
        one = {}
        for k in on:
            one.setdefault(tuple(X[k, :24]), []).append(k)
        for m in (0, 1):
            hit = {}
            for q in c["Q"]:
                for u in c[f]:
                    for h in H:
                        w = tuple(-(X[q] + X[u] + X[h])[:24])
                        for y in ([()] if not any(w) else []) if m == 0 else [(k,) for k in one.get(w, [])]:
                            t = X[[q, u, h, *y]].sum(0)
                            if REACH.ok(t[24:32], t[32:]):
                                e = hit.setdefault((tag(S, M.P[h]), tag(S, M.P[u]), " ".join(tag(S, M.P[k]) for k in y)), [0, set()])
                                e[0] += 1
                                e[1].add(h)
            print(f"      Q {f} Higgs, {m} values on: ", {k: (a, "massless part of these Higgs", round(float(sum((np.abs(K[H.index(h)])**2).sum() for h in b)), 3)) for k, (a, b) in hit.items()})


def one(d, n):
    """Signature 5, row n: may the value that gives the up mass point along ONE family index?  D = 0 of the whole group by an exact integer programme; then D = F = 0 with core_level2_signs (12 starts, fixed seed)."""
    v, o, row = next(x for x in list(signatures(d).values())[5] if x[0]["n"] == int(n))
    S, M, lab, c, zero, on, (A, B, W, g) = setup(v, o, row)
    Z, P, N = Signed(S, M, cubics(load(row)[1])), M.P[zero], len(zero)
    X, t = np.round(72 * M.X).astype(np.int64), [tag(S, M.P[k]) for k in zero]
    print("   cubic terms among neutral fields:", dict(Counter(" * ".join(sorted(t[zero.index(int(x))] for x in q)) for q in Z.cu if all(int(x) in zero for x in q))))
    fam = next(i for i, x in enumerate(S.fac) if tag(S, M.P[c["Q"][0]]).split()[0] == f"3#{i}")
    part = lambda i, f: tuple(np.round(24 * np.linalg.pinv(S.fac[f]) @ (S.fac[f] @ P[i])).astype(int).tolist())  # noqa: E731
    sv = [i for i in range(N) if f"3b#{fam}" in t[i].split()]
    first = [i for i in sv if part(i, fam) == part(sv[0], fam)]
    use = [i for i in first if any(not (X[q] + X[u] + X[h] + X[zero[i]])[:24].any() for q in c["Q"] for u in c["u"] for h in c["H"])]
    roots = {tuple(np.round(24 * r).astype(int)) for r in S.roots()}
    pairs = [(i, j) for i in range(N) for j in range(i + 1, N) if tuple(np.round(24 * (P[i] - P[j])).astype(int)) in roots]
    lock = [[i for i in range(N) if np.abs(P[i] @ x).max() > .5] for x in (A[0].T, B[0][:, None])]
    I, O, E = np.eye(N), np.zeros((P.shape[1], N)), np.zeros((len(pairs) + 2, 2 * N))
    for r, (i, j) in enumerate(pairs):
        E[r, [N + i, N + j]] = 1
    for r, q in enumerate(lock):
        E[len(pairs) + r, [N + i for i in q]] = -1
    for i in first:
        hi, lo = np.r_[np.full(N, 20.), np.ones(N)], np.zeros(2 * N)
        hi[[j for j in sv if j != i]] = 0
        hi[i] = lo[i] = 1
        r = milp(np.r_[np.zeros(N), np.ones(N)], integrality=np.r_[np.zeros(N), np.ones(N)], bounds=Bounds(lo, hi), options={"time_limit": 20}, constraints=[
            LinearConstraint(np.hstack([P.T, O]), -1e-9, 1e-9), LinearConstraint(np.hstack([I, -20 * I]), -np.inf, 0), LinearConstraint(np.hstack([I, -.01 * I]), 0, np.inf),
            LinearConstraint(E, -np.inf, np.r_[np.ones(len(pairs)), -1, -1])])
        print(f"   value {i} alone, gives an up mass: {i in use}; D = 0 of the whole group with both copies joined:", "no solution" if r.x is None else [(t[j], round(float(r.x[j]), 2)) for j in range(N) if r.x[j] > 1e-6])
    keep = [zero[i] for i in range(N) if i not in sv or i in first]
    z, V = Z.solve(keep, Z.singlets(A, B, keep), [[zero[i] for i in q if zero[i] in keep] for q in lock] + [[zero[i] for i in use]], tries=12, T=M.P.sum(0))
    print(f"   D = F = 0 (cubic) with the value on one family index: smallest V = {V:.4f}, largest |F| = {np.abs(Z.F(z)).max():.3f}", "solved" if V < 1e-20 else "NOT reached")


if __name__ == "__main__":
    f, *args = sys.argv[1:]
    print(f"== {f}", flush=True)
    globals()[f](*args)
