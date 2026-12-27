# ruff: noqa: E501
"""Neutrinos at one certified zero of wide2_chosen.py, in mpmath with 50 digits (task wide2-chosen, second part).

Mass matrix of the neutral fermions that are odd under the exact matter parity: the neutral components of the doublets L of the lepton phase, those of the doublets H of
the conjugate phase (their mass partners), and the odd singlets N. Entries: H x L (mass, up to DEG - 2 vevs), L x H_u x N (Yukawa, up to DEG - 3 vevs, times v = 174 GeV
with the light H_u of the Higgs block), N x N (up to DEG - 2 vevs). Coefficients: the exact numbers of the draw (e62f_set_point.Many.coef). The terms of every entry are
found once; the coefficients of the matter terms are drawn DRAWS times, W itself fixed.
Massless: singular value below 1e-30 of the largest, counted with 50 digits. No double precision threshold is used anywhere.
Not included: H x L(H_d phase) x N with the vev of H_d; terms above those orders. The diagonal of N N has the factor 2 of the second derivative since goldstone-review (GOLDSTONE=old leaves it out).
Run, in agents/opus-5.5-high:  python scripts/FILE LABELS TERMS CHAR RESULTS.jsonl LINE,INDEX DRAWS OUT.jsonl
"""

import json
import sys
import time

import goldstone as gs
import mpmath as mp
import numpy as np
from e62f_set_rules import guard, memory

mp.mp.dps = 50
MS, V = 1.12 * 1.217e18, 174.0


def main(labels, terms, char, src, where, draws, out):
    import wide2_chosen as w
    from allorders_point import small
    from e62f_set_full import Full
    from e62f_set_point import Many
    from e62f_set_search import Problem

    guard()
    t0 = time.time()
    line, idx = (int(v) for v in where.split(","))
    r = [json.loads(s) for s in open(src, encoding="utf8")][line]
    z0, deg = r["zeros"][idx], r["degree of W"]
    p = Problem(labels, terms, int(char), deg)
    c = p.c
    w.normalise(c)
    full = Full(p, w.XI, r["seed of the coefficients"])
    m = Many(full)
    x = {c.name.index(k): mp.mpc(mp.mpf(a), mp.mpf(b)) for k, (a, b) in z0["x"].items()}
    onl = sorted(x)
    z = small(c, onl)
    xs = [x[j] for j in onl]
    mod, ph, st = c.mod, c.char["phases"], p.t["st"]
    ls = [j for j in st.get("L", []) if c.phase[j] == ph["L"] % mod]
    hs = [j for j in st.get("H", []) if c.phase[j] == -ph["L"] % mod]
    ns = [j for j, t in enumerate(c.type) if t == "1" and c.phase[j] % mod]
    h1, l2 = p.h1, p.l2
    rows = {}

    def find(f, top):
        if sum(c.phase[j] for j in f) % mod:
            return []
        return [(k, y) for k in range(top + 1) for y in z.terms(f, k)]

    for a in h1:
        for b in l2:
            rows[a, b] = find((a, b), deg - 2)
    for a in hs:
        for b in ls:
            rows[a, b] = find((a, b), deg - 2)
    for i in ls:
        for h in h1:
            for n in ns:
                rows[i, h, n] = find((i, h, n), deg - 3)
    for a, i in enumerate(ns):
        for j in ns[a:]:
            rows[i, j] = find((i, j), deg - 2)
    print("fields L, H, N", len(ls), len(hs), len(ns), "entries", len(rows), "with terms", sum(bool(v) for v in rows.values()), "terms", sum(map(len, rows.values())), f"{time.time() - t0:.0f} s {memory():.0f} MB", flush=True)
    res = {"key": c.d["key"], "char": int(char), "zero": where, "seed of the coefficients": r["seed of the coefficients"], "doublets L, partner doublets H, odd singlets N": [len(ls), len(hs), len(ns)],
           "entries with terms: H L, L H_u N, N N": [sum(bool(rows[a, b]) for a in hs for b in ls), sum(bool(rows[i, h, n]) for i in ls for h in h1 for n in ns), sum(bool(rows[i, j]) for a, i in enumerate(ns) for j in ns[a:])],
           "least vevs of L H_u N and of N N": [min((k for i in ls for h in h1 for n in ns for k, _ in rows[i, h, n]), default=None), min((k for a, i in enumerate(ns) for j in ns[a:] for k, _ in rows[i, j]), default=None)], "draws": []}  # fmt: skip
    keep = dict(full.r)
    v = mp.mpf(V) / mp.mpf(MS)

    def val(f):
        t = mp.mpc(0)
        for _, y in rows[f]:
            co = m.coef([*f, *(onl[q] for q in y)])
            for q in y:
                co *= xs[q]
            t += co
        return t

    for d in range(int(draws)):
        full.r = dict(keep)
        full.rng = np.random.default_rng(7000 + d)
        hl = mp.matrix(len(h1), len(l2))
        for a, i in enumerate(h1):
            for b, j in enumerate(l2):
                hl[a, b] = val((i, j))
        u, sv, _ = mp.svd_c(hl if hl.rows >= hl.cols else hl.T.copy(), full_matrices=True) if min(hl.rows, hl.cols) > 1 else (None, [abs(hl[0, 0])], None)
        if hl.rows == 1:
            hu = [mp.mpc(1)]
        else:  # the left null direction of the Higgs block (the lightest one)
            uu = mp.svd_c(hl * hl.H, full_matrices=True)[0]
            hu = [mp.conj(uu[a, hl.rows - 1]) for a in range(hl.rows)]
        nl, nh, nn = len(ls), len(hs), len(ns)
        n = nl + nh + nn
        mm = mp.matrix(n, n)
        for a, i in enumerate(hs):
            for b, j in enumerate(ls):
                mm[b, nl + a] = mm[nl + a, b] = val((i, j))
        for b, i in enumerate(ls):
            for q, k in enumerate(ns):
                t = v * mp.fsum(hu[a] * val((i, h, k)) for a, h in enumerate(h1))
                mm[b, nl + nh + q] = mm[nl + nh + q, b] = t
        for a, i in enumerate(ns):
            for b in range(a, nn):
                mm[nl + nh + a, nl + nh + b] = mm[nl + nh + b, nl + nh + a] = val((i, ns[b])) * (2 if a == b and not gs.old() else 1)  # second derivative of N_a N_a
        mn = mm[nl + nh :, nl + nh :]
        sn = sorted(mp.svd_c(mn, compute_uv=False), reverse=True)
        uu, sa, _ = mp.svd_c(mm)
        top = max(sa)
        st8 = []
        for q in range(n):
            wl = mp.fsum(abs(uu[b, q]) ** 2 for b in range(nl))
            st8.append((sa[q], wl))
        st8.sort(key=lambda t: t[0])
        zero_n = sum(1 for t in sn if t < mp.mpf(10) ** -30 * sn[0]) if sn[0] else nn
        zero_all = sum(1 for t, _ in st8 if t < mp.mpf(10) ** -30 * top)
        light = [(t, wl) for t, wl in st8 if wl > mp.mpf("0.05")][:6]
        row = {"draw": d, "mu, GeV (Higgs block, smallest singular value)": float(min(sv) * MS) if len(sv) == min(hl.rows, hl.cols) else 0.0,
               "odd singlets without Majorana mass (below 1e-30 of the largest, 50 digits)": int(zero_n), "smallest N masses, GeV": [mp.nstr(t * MS, 4) for t in sorted(sn)[:6]], "largest N mass, GeV": mp.nstr(sn[0] * MS, 4),
               "massless states of the whole matrix (below 1e-30)": int(zero_all), "lightest twelve states: (mass in eV, weight on the doublets L)": [(mp.nstr(t * MS * 1e9, 4), mp.nstr(wl, 3)) for t, wl in st8[:12]],
               "lightest states with weight on L above 0.05: (eV, weight)": [(mp.nstr(t * MS * 1e9, 4), mp.nstr(wl, 3)) for t, wl in light]}  # fmt: skip
        res["draws"].append(row)
        print(json.dumps(row), f"{time.time() - t0:.0f} s {memory():.0f} MB", flush=True)
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(res) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
