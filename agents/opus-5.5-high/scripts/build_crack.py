# ruff: noqa: E501, E731
"""build-crack: can matter parity break a little in M1 and M65? (R17804-R17819, R17830-R17839)

m65  : exact symmetries of order 2 and 3 of the string that act as lepton or baryon symmetries on the three net families; what the stored sets leave; odd neutral fields, their masses at the stored vacua, and the first products with one odd field
windows : what the gauginos and the neutrinos ask of L Hu
m1 P : the stored points P1 and P2: least number of even values in L Hu N, u d d N and (u d d)^2
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_crack.py m65    (needs build_m65two.py and its data, branch build-planefam)
     SCRATCH=<folder with L.pkl, f.pkl, parts.json of m1-joint> ... build_crack.py m1
"""
import sys
import time
from collections import Counter

import numpy as np

# charge of (Q, u, d, L, e), Q and u, d, e left-handed as in W
AIMS = {"matter parity": (2, (1, 1, 1, 1, 1)), "lepton parity": (2, (0, 0, 0, 1, 1)), "baryon parity": (2, (1, 1, 1, 0, 0)),
        "lepton rule of three": (3, (0, 0, 0, 1, 2)), "baryon rule of three": (3, (0, 2, 1, 2, 2)), "u d d alone, other rule of three": (3, (0, 0, 0, 2, 1))}


def rank(A, p):
    A, r = np.array(A, dtype=np.int64) % p, 0
    for c in range(A.shape[1]):
        k = np.nonzero(A[r:, c])[0]
        if not len(k):
            continue
        A[[r, r + k[0]]] = A[[r + k[0], r]]
        A[r] = A[r] * pow(int(A[r, c]), -1, p) % p
        o = np.arange(len(A)) != r
        A[o] = (A[o] - np.outer(A[o, c], A[r])) % p
        r += 1
        if r == len(A):
            break
    return r


def null(A, p):
    """basis of h with A h = 0 mod p"""
    n, A = A.shape[1], np.array(A, dtype=np.int64) % p
    piv, r = [], 0
    for c in range(n):
        k = np.nonzero(A[r:, c])[0] if r < len(A) else []
        if not len(k):
            continue
        A[[r, r + k[0]]] = A[[r + k[0], r]]
        A[r] = A[r] * pow(int(A[r, c]), -1, p) % p
        o = np.arange(len(A)) != r
        A[o] = (A[o] - np.outer(A[o, c], A[r])) % p
        piv.append(c)
        r += 1
    out = []
    for c in (c for c in range(n) if c not in piv):
        h = np.zeros(n, dtype=np.int64)
        h[c] = 1
        for i, q in enumerate(piv):
            h[q] = -A[i, c] % p
        out.append(h)
    return np.array(out).reshape(-1, n)


def symmetries(kinds, roots, extra=None):
    """kinds: {name: (charges, net sign)}; every element of order p, trivial on ROOTS, whose net families have the aimed charge; all aims of one order in one pass"""
    for p in (2, 3):
        aims, t0 = {k: q for k, (o, q) in AIMS.items() if o == p}, time.time()
        N = null(roots, p)
        X = [((x @ N.T) % p).astype(np.int16) for x, _ in kinds.values()]
        found, first, total, block = Counter(), {k: [] for k in aims}, p ** len(N), 3**12 if p == 3 else 2**16
        for a in range(0, total, block):
            i = np.arange(a, min(a + block, total))
            c = np.stack([(i // p**j) % p for j in range(len(N))], 1).astype(np.int16)
            left = {k: np.ones(len(c), bool) for k in aims}
            for n, ((_, sg), x) in enumerate(zip(kinds.values(), X, strict=True)):
                some = np.nonzero(np.any(list(left.values()), 0))[0]
                if not len(some):
                    break
                v = (c[some] @ x.T) % p
                pos, neg = np.maximum(sg, 0), np.maximum(-sg, 0)                # an anti-field of class z counts against class -z
                net = np.stack([(v == z) @ pos - (v == (-z) % p) @ neg for z in range(p)], 1)
                for k, q in aims.items():
                    ok = (net == [3 if z == q[n] else 0 for z in range(p)]).all(1)
                    left[k][some[~ok]] = False
            for k in aims:
                found[k] += int(left[k].sum())
                first[k] += list((c[left[k]] @ N) % p)[: 2000 - len(first[k])]
        for k in aims:
            print("   ", k, f"order {p}: elements tried {total}, found {found[k]}", *(extra(p, first[k]) if extra and first[k] else []), flush=True)
        print("    seconds", round(time.time() - t0, 1))


def m65():
    import build_m65two as A
    G, B = A.G, A.B
    v, E = A.ready(18)
    s, f = v.s, v.f
    Bs = G.lattice_basis(f.raw)
    x = G.coords(Bs, f.raw)
    rt = G.coords(Bs, np.array([(r @ np.array(G.CT[b]).T) * 54 for b in ((0, 2) if s.six else (0, 1)) for r in G.SM[:3]]))
    kinds = {}
    for k, z in B.KIND.items():
        g = np.array([int(m) * ((tuple(w) == tuple(v.o * y for y in z)) - (tuple(w) == tuple(-v.o * y for y in z))) for w, m in zip(s.w.tolist(), f.m, strict=True)])
        i = np.nonzero(g)[0]
        kinds[k] = (x[i], g[i])
        print("   ", k, "net", int(g.sum()), "fields", len(i))
    lk = [(a, "colour" if s.w1[a, :2].any() else "weak") for a in s.links]

    def joins(p, hs):
        """fields that join the two copies and are neutral: without one of each the copies stay apart"""
        return [Counter(" + ".join(sorted({n for a, n in lk if not (x[a] @ h) % p})) or "no join" for h in hs)]
    print("M65: exact symmetries of the whole string by their action on the net families")
    symmetries(kinds, rt, joins)
    xf = v.lib                                       # integer charges of every field of the model
    q = Counter()
    vis = G.coords(Bs, np.array([(r @ np.array(G.CT[b]).T) * 54 for b in ((0, 2) if s.six else (0, 1)) for r in G.SM[:3]]))
    for E_, _, _ in A.sets():
        M = np.vstack([xf[list(E_)], vis])
        r = rank(M.T, 1000003)
        q[len(E_), r - rank(M.T, 2), r - rank(M.T, 3), r - rank(M.T, 5)] += 1
    print("stored sets: (fields on, factors of order 2, 3, 5 left):", dict(q))
    odd = [int(a) for a in np.nonzero(v.neu & (v.p == 1) & ~v.ch)[0]]
    pr = [(a, b) for i, a in enumerate(odd) for b in odd[i:]]
    keep = []
    G.terms(v, E, pr, 4, keep)
    by = {}
    for a, b in ((a, b) for a in range(v.n) for b in range(v.n) if v.p[a] != v.p[b]):
        by.setdefault(tuple(np.round(v.X[a] - v.X[b], 5) + 0.0), 1)
    vis_ = np.array([r for r in f.roots])
    neutral = [r for r in vis_ if (abs(r @ s.D.T) < 1e-6).all() and (abs(r @ f.roots[v.K].T) < 1e-6).all()]
    eaten = sum(tuple(np.round(r, 5) + 0.0) in by for r in neutral)
    print("odd neutral fields", len(odd), "| broken neutral roots", len(neutral), "of them odd (each eats one odd field)", eaten)
    D = A.json.loads(A.STORE.read_text())
    good = [k for k, z in D.items() if k.split()[0] == "18" and len(k.split()) == 3 and z["look"]["extra"] == 0 and z["look"]["whole"] == "{}" and min(z["look"]["hidden"]) > 1e-5]
    pos = {a: i for i, a in enumerate(E)}
    lh = [(a, b) for a in G.sel(v, (0, 0, 1, -3), 1) for b in G.sel(v, (0, 0, -1, 3), 0)]
    for key in good:
        val = abs(np.array(D[key]["re"]) + 1j * np.array(D[key]["im"]))
        lo = []
        for seed in range(8):
            rng = np.random.default_rng(seed)
            M = np.zeros((len(odd),) * 2, complex)
            for j, _, mon in keep:
                a, b = (odd.index(t) for t in pr[j])
                z = rng.uniform(.7, 1.4) * np.exp(2j * np.pi * rng.random()) * np.prod([val[pos[o]] for o in mon])
                M[a, b] += z
                M[b, a] += z * (a != b)
            w = np.linalg.svd(M, compute_uv=False)[::-1]
            lo.append(w[eaten])
        print("vacuum", key, "| lightest odd field that is not eaten, in string units, eight draws:", f"{min(lo):.0e} to {max(lo):.0e}")
    # one weight per particle, so that colour and weak close: u (0,1), d (1,-1), d (-1,0); Q (1,0), d (-1,0); L up, L down
    sel = lambda z, o=1: G.sel(v, z, o)
    u, d1, d2, dq = sel((0, 1, 0, -4)), sel((1, -1, 0, 2)), sel((-1, 0, 0, 2)), sel((-1, 0, 0, 2))
    q, lu, ld, e = sel((1, 0, 1, 1)), sel((0, 0, 1, -3)), sel((0, 0, -1, -3)), sel((0, 0, 0, 6))
    same = lambda a, b: v.lab(a).split(":")[1] == v.lab(b).split(":")[1]
    udd = [(a, b, c) for a in u for b in d1 for c in d2 if not same(b, c)]
    print("odd fields u, d, Q, L, e", len(u), len(d1), len(q), len(lu), len(e))
    es = [()] + [(a,) for a in E] + [(a, b) for i, a in enumerate(E) for b in E[i:]]
    hs = [int(sum(v.h[a] for a in z)) for z in es]
    no = set(odd)
    for name, z in (("L Hu", lh), ("u d d", udd), ("Q L d", [(a, b, c) for a in q for b in ld for c in dq]), ("L L e", [(a, b, c) for a in lu for b in ld for c in e if not same(a, b)])):
        n, kinds_, one = Counter(), {}, {}
        for t in z:
            ht = int(sum(v.h[a] for a in t))
            for m_, hh in zip(es, hs, strict=True):
                for N in v.byh.get(-ht - hh, []):
                    if N in no and v.m.right([*t, N, *m_]):
                        n[len(m_)] += 1
                        kinds_.setdefault(len(m_), set()).add(N)
                        one.setdefault(len(m_), [v.lab(a) for a in (*t, N, *m_)])
        k0 = min(n, default=None)
        print("   ", name, "x one odd field x 0, 1, 2 even values:", dict(sorted(n.items())), "| odd fields that enter", {k: len(a) for k, a in sorted(kinds_.items())}, "| e.g.", one.get(k0))
    S_ = Counter(int(sum(v.h[a] for a in t)) for t in udd)
    hit = [(t, g) for t in udd if -int(sum(v.h[a] for a in t)) in S_ for g in udd if int(sum(v.h[a] for a in g)) == -int(sum(v.h[a] for a in t)) and v.m.right([*t, *g])]
    print("    (u d d)(u d d) without values:", len(hit), [v.lab(a) for a in (*hit[0][0], *hit[0][1])] if hit else "")


def windows():
    """by hand, order-one factors 1: gauginos leave through L Hu alone; what the neutrino masses allow"""
    MP, v2 = 2.435e18, 174**2 / 2
    for m in (1e6, 1e7, 1e8, 1e9):
        H = np.sqrt(np.pi**2 * 10.75 / 90) * 4.1e-3**2 / MP
        lo = np.sqrt(H * 32 * np.pi / (.13 * .03 * m))
        hi = np.sqrt(.05e-9 * .05 * m / (91.2**2 / 2))
        print(f"m {m:.0e} | mu'/mu from {lo:.0e} (nuclei) to {hi:.0e} (neutrino) | mu'/Ms at most {hi * 1.5 * m / 5e17:.0e} | coupling L Hu N of a neutral N of mass m at most {np.sqrt(.05e-9 * m / v2):.0e}")


def m1(point="P1", most="7", secs="45"):
    """stored point of M1: what it leaves, and the least number of even values in the products with one odd field and in (u d d)^2"""
    import json

    import core_fair1 as c
    c.load()
    m, T, N = c.m, c.T, c.m.c.name
    z = json.loads((c.HERE / "core_m1both.json").read_text())[point]
    on = [c.at[n] for n in z["names"]]
    b = m.lattice(c.ct.neu[on])
    red = lambda v: c.reduce(b, np.array(v))
    x, zero, w = m.x, red(0 * m.t), red(m.t)
    cl = Counter(red(x[j]) for j in c.ct.neu)
    print(point, "values on", len(on), "| classes of the neutral fields under what is left", len(cl), sorted(cl.values()), "| W is neutral", w == zero)
    odd = [j for j in c.ct.neu if red(x[j]) != zero]
    t = c.gr.Terms(str(c.SCR / "L.pkl"), 0, z["names"])
    ok = lambda f: red(sum(x[j] for j in f)) == w
    # a doublet or quark is odd when its product with one odd neutral field closes the family coupling
    LH = [(j, h) for j in T["L"] for h in T["H"] if not ok((j, h))]
    dd = [(a, b_) for i, a in enumerate(T["d"]) for b_ in T["d"][i + 1:]]
    udd = [(u, *q) for u in T["u"] for q in dd if not ok((u, *q))]
    print("odd neutral fields", len(odd), "| odd pairs L Hu", len(LH), "| odd u d d", len(udd))
    h = t.c.h
    even = [t.table(k)[0] for k in range(5)]

    def least(fs, name):
        """meet in the middle on the hash of the charges; then the full rule for the products found"""
        t0, f = time.time(), np.array(fs)
        with np.errstate(over="ignore"):
            g = -h[f].sum(1)
        for k in range(int(most) + 1):
            hit = 0
            if k <= 4:
                i = np.searchsorted(even[k], g)
                cand = np.nonzero(even[k][np.minimum(i, len(even[k]) - 1)] == g)[0]
            else:
                cand = np.arange(len(f))
            for q in cand:
                r = t.rows(tuple(int(v) for v in f[q]), k)
                if len(r):
                    hit += 1
                    if hit == 1:
                        first = [N[v] for v in f[q]], [N[t.on[v]] for v in r[0]]
                if time.time() - t0 > float(secs):
                    print("   ", name, "stopped at", k, "even values, found so far", hit, flush=True)
                    return
            if hit:
                print("   ", name, "first with", k, "even values:", hit, "sets of outer fields, e.g.", *first, round(time.time() - t0, 1), "s", flush=True)
                return
        print("   ", name, "none with up to", most, "even values", flush=True)
    least([(*p, n) for p in LH for n in odd], "L Hu N")
    least([(*p, n) for p in udd for n in odd], "u d d N")
    two = [(*p, *q) for i, p in enumerate(udd) for q in udd[i:]]
    print("    pairs of odd u d d", len(two))
    least(two, "(u d d)(u d d)")


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True)
    {"windows": windows, "m65": m65, "m1": m1}[sys.argv[1]](*sys.argv[2:])
