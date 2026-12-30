# ruff: noqa: B007, B023, E501, E731, E741
"""core-review104: hostile check of the points of core-dpair on M1 (551D40AD725A), field 104.0 on  (report core-review104.md, R13840 to R13859)

Own listing of the products allowed by the string data (raw labels L.pkl: sectors, right charge, right momentum, weights); no import of core_dpair.py.

control          : my rules against the exact table of W and against core_review1_terms.py (37 fields, to eight fields)
terms K "NAMES"  : products with 104.0 to K fields, the 38 fields (and NAMES) on, F of ALL 128 neutral fields; my necessary linear rules, then the complete rules of core_review1_terms.py
lone             : every F to eight fields: how many products that are not zero, and sizes at the two points of core-dpair
pushes LO HI on|off : products of LO to HI fields with every field on, or F that have no product to eight fields
long K           : the same with the large fields only, to K fields
ten              : the new equations of ten fields and who balances them;  small K : who could balance the twelve-field product, and what that opens
absorb           : pushes against the masses at the points;  forces : D, generators broken, charges left;  coefficient : closed form of -0.891
again N          : the points solved with other draws of the equations -> WORK/again.pkl
charged K        : mass and proton products (EXTRA="104.0 94.1 87.1 124.0") -> WORK/charged.pkl;  floor TAG DRAWS SIZE : proton floor (same EXTRA; TAG may be "P1+0.05 equations 2")
running TAG      : the three forces, own running;  higgs : ceiling against tan(beta) and mixing
WORK must hold core_dpair.json (branch core-dpair @ 24cd73a1) and four.pkl of `core_review1_terms.py four 8`.  LABELS = SCRATCH/L.pkl of task m1-joint.
Run: SCRATCH=.. LABELS=.. WORK=.. PYTHONPATH=../../../src:. python core_review104.py <command>      (each under a minute)
"""
import itertools
import json
import os
import pickle
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

N37 = "2.0 3.0 10.1 23.5 27.0 28.0 35.1 40.0 48.0 52.0 56.0 57.1 59.1 59.2 60.0 61.1 63.0 65.0 67.0 69.0 69.1 70.1 80.0 89.0 95.0 101.1 101.2 109.0 111.0 112.0 115.0 115.1 118.0 119.0 120.0 123.0 131.0".split()
SMALL = ["94.1", "87.1", "124.0"]
WORK = Path(os.environ["WORK"])


class Labels:
    """one row per component: weight (22, colour and weak projected out for neutral ones by being zero), sector (2), right charge (3), right momentum (6)"""

    def __init__(self):
        z = pickle.loads(Path(os.environ["LABELS"]).read_bytes())
        self.name, w, s, r, p = [], [], [], [], []
        for i, m in enumerate(z["mult"]):
            for h, q in enumerate(m["high"]):
                if tuple(m["types"][h]) == (0, 0, 0, 0):
                    self.name.append(f"{i}.{h}")
                    w.append(q)
                    s.append(m["g"])
                    r.append(m["rB"])
                    p.append(m["PR"])
        self.w, self.s, self.r, self.p = (np.array(x, np.int64) for x in (w, s, r, p))
        self.at, self.unit = {n: i for i, n in enumerate(self.name)}, int(z["UR"])

    def right(self, ix):
        """picture changes: m_i of them in plane i, each brings one of three vectors that add to zero; planes 1, 2 are seen only through the sum of their two coordinates (the half turn exchanges them)"""
        u, m, p = self.unit, -self.r[ix].sum(0) - 6, self.p[ix].sum(0)
        if (m < 0).any() or (m % 6).any() or (self.s[ix].sum(0) % (6, 3)).any():
            return False
        for i in range(3):
            k = int(m[i] // 6)
            v = {(0, 0)}
            for _ in range(k):
                v = {(a + x, b + y) for a, b in v for x, y in ((1, 0), (0, 1), (-1, -1))}
            a, b = int(p[2 * i]), int(p[2 * i + 1])
            if i < 2:
                if not any((a + b) == u * (x + y) for x, y in v):
                    return False
            elif not any((a + u * x, b + u * y) == (0, 0) for x, y in v):
                return False
        return True


def halves(lab, on, k, key):
    n = len(on)
    t = np.fromiter(itertools.chain.from_iterable(itertools.combinations_with_replacement(range(n), k)), np.int8).reshape(-1, k) if k else np.zeros((1, 0), np.int8)
    h = np.zeros(len(t), np.int64)
    with np.errstate(over="ignore"):
        for c in range(k):
            h += (lab.w[on] @ key)[t[:, c]]
    o = np.argsort(h, kind="stable")
    return h[o], t[o]


def listing(lab, on, eqs, k, must=None):
    """products of k values of ON whose weights cancel those of the field g (None: product of fields that are on), for g in EQS; MUST: index that has to appear"""
    key = np.random.default_rng(104).integers(-2**60, 2**60, 22)
    on, out = [lab.at[n] for n in on], {}
    (h, t), (hb, tb) = halves(lab, on, (k + 1) // 2, key), halves(lab, on, k // 2, key)
    for g in eqs:
        f = [] if g is None else [lab.at[g]]
        with np.errstate(over="ignore"):
            want = -(lab.w[f] @ key).sum() - hb
        lo, hi = np.searchsorted(h, want), np.searchsorted(h, want, "right")
        n, z = hi - lo, []
        for a in np.array_split(np.arange(len(n)), max(1, int(n.sum() // 3_000_000) + 1)):       # each product once: the larger half ends where the smaller one begins
            c = n[a]
            i = np.repeat(a, c)
            if len(i):
                x, y = t[np.arange(len(i)) - np.repeat(np.cumsum(c) - c, c) + np.repeat(lo[a], c)], tb[i]
                ok = x[:, -1] <= y[:, 0] if y.shape[1] and x.shape[1] else np.ones(len(i), bool)
                z += map(tuple, np.c_[x[ok], y[ok]].tolist())
        z = [r for r in z if must is None or must in r]
        out[g] = [r for r in z if not lab.w[[*f, *(on[i] for i in r)]].sum(0).any() and lab.right([*f, *(on[i] for i in r)])]
    return out


def terms(top="8", more=""):
    import core_review1_terms as ct
    lab, t0 = Labels(), time.time()
    on = [*N37, "104.0", *more.split()]
    must, res = 37, defaultdict(list)
    print("neutral fields", len(lab.name), "| fields on", len(on))
    for k in range(2, int(top)):
        z = listing(lab, on, [n for n in lab.name if n not in on], k, must) | listing(lab, on, [None], k + 1, must)
        n0 = sum(map(len, z.values()))
        for g, rows in z.items():
            for r in rows:
                w = [*([] if g is None else [g]), *(on[i] for i in r)]
                if ct.allowed([ct.NAME.index(x) for x in w], 0):
                    res[g].append(" ".join(on[i] for i in r))
        print(k + 1, "fields: products with 104.0 by the linear rules, one field off", n0 - len(z.get(None, [])), "| with every field on:", len(z.get(None, [])), "| allowed so far", {str(g): len(v) for g, v in res.items()}, f"{time.time() - t0:.0f} s", flush=True)
    for g, v in res.items():
        print("F(" + g + ")" if g else "all on", *v[:12], sep=" | ")
    (WORK / f"terms{top}{more.replace(' ', '_')}.pkl").write_bytes(pickle.dumps(dict(res)))


def pushes(low="9", top="11", part="on off"):
    """products of 9 to TOP fields: with every field on (they push the vacuum), and F of the off fields that has no product to eight fields; sizes at the two points with coefficient 0.3 x 2.5^(fields - 3) / symmetry"""
    from math import factorial

    import core_review1_terms as ct
    lab, t0, on = Labels(), time.time(), [*N37, "104.0"]
    X = {t: {n: abs(v) for n, v in stored(t)[1].items()} for t in TAGS}
    have, res = set(system()[0]), []
    size = lambda x, w, f: .3 * 2.5035**(f - 3) * np.prod([x[n] for n in w]) / np.prod([factorial(v) for v in Counter(w).values()])
    for k in range(int(low), int(top) + 1) if "on" in part.split() else ():
        for r in listing(lab, on, [None], k)[None]:
            w = [on[i] for i in r]
            if ct.allowed([ct.NAME.index(q) for q in w], 0):
                e, p = Counter(w), {}
                for t, x in X.items():
                    v = size(x, w, k)
                    n = max(e, key=lambda q: e[q] / x[q])
                    p[t] = (float(f"{v:.1e}"), float(f"{v * e[n] / x[n]:.1e}"), n)
                res.append((k, " ".join(w), p))
        print(k, "fields, every field on:", sum(q[0] == k for q in res), f"{time.time() - t0:.0f} s", flush=True)
        for q in sorted((q for q in res if q[0] == k), key=lambda q: -q[2][TAGS[0]][1])[:25]:
            print("   ", *q, sep=" | ")
    for k in range(int(low), int(top) + 1) if "off" in part.split() else ():
        for g, rows in listing(lab, on, [n for n in lab.name if n not in on and n not in have], k - 1).items():
            rows = [[on[i] for i in r] for r in rows]
            rows = [w for w in rows if ct.allowed([ct.NAME.index(q) for q in [g, *w]], 0)]
            if rows:
                print(k, f"fields, new equation F({g}):", len(rows), "products, with 104.0", sum("104.0" in w for w in rows), {t: f"{max(size(x, w, k) for w in rows):.1e}" for t, x in X.items()}, *(" ".join(w) for w in rows[:2]), sep=" | ", flush=True)


TAGS = ("P1+0.05", "P2+0.2,56=0.01")


def stored(tag):
    z = json.loads((WORK / "core_dpair.json").read_text())[tag]
    return z, {n: np.exp(float(a) + 1j * float(b)) for n, (a, b) in zip(z["names"], z["log values"], strict=True)}


def system(draw=0, top=8):
    """coefficients of the equations, {field: [(fields, c, product)]}: exact to four fields, computed with none or two twist fields, else drawn (numbers of core_m1vac); the products are those of MY list"""
    import core_m1vac as v
    lab, p, eq, lost = Labels(), v.Point(int(draw), int(top)), defaultdict(list), []
    co = {}
    for j, rows in p.eq.items():
        for k, c, e in rows:
            co[p_name(v, j), tuple(np.repeat(np.arange(37), e.astype(int)).tolist())] = c
    zero = v.json.loads((v.c1.HERE / "core_review1.json").read_text())["neutral"]
    for k in range(2, int(top)):
        for g, rows in listing(lab, N37, [n for n in lab.name if n not in N37], k).items():
            for r in rows:
                if (g, r) in co:
                    eq[g].append((k + 1, complex(co[g, r]), r))
                else:
                    w = " ".join(v.ct.NAME[q] for q in sorted(v.ct.NAME.index(x) for x in [g, *(N37[i] for i in r)]))
                    lost.append((g, " ".join(N37[i] for i in r), zero.get(w, "zero in the exact table" if k < 4 else "hidden invariant or reversed labels")))
    return eq, lost, p


def p_name(v, j):
    return v.ct.NAME[j]


def lone(draws="4"):
    """equations with one product that is not zero, order by order, and the size of every F at the two points"""
    eq, lost, _ = system()
    print("equations to eight fields", len(eq), "| products", sum(map(len, eq.values())), "| allowed by charges and zero by a rule:", len(lost))
    for q in lost:
        print("   zero:", *q, sep=" | ")
    for top in range(3, 9):
        n = {g: [r for k, _, r in z if k <= top] for g, z in eq.items()}
        print("to", top, "fields: equations", sum(bool(z) for z in n.values()), "| with ONE product", [f"F({g}): " + " ".join(N37[i] for i in z[0]) for g, z in n.items() if len(z) == 1])
    for tag in TAGS:
        _, x = stored(tag)
        for g, z in eq.items():
            t = [(c * np.prod([x[N37[i]] for i in r]), k) for k, c, r in z]
            a = sorted((abs(q) for q, _ in t), reverse=True)
            print("  ", tag, f"F({g})", len(t), "products | sum", f"{abs(sum(q for q, _ in t)):.1e}", "| two largest", [f"{q:.1e}" for q in a[:2]], "| largest by number of fields", {k: f"{max(abs(q) for q, j in t if j == k):.0e}" for k in sorted({j for _, j in t})})


def small(top="9"):
    """who could balance the twelve-field product in F(104.0): short products with two fields that are off; and the equations F that those two then open, to TOP fields, with the two on"""
    import core_review1 as c1
    import core_review1_terms as ct
    lab, tab = Labels(), {}
    own = {r[0]: ct.NAME[j] for j, r in enumerate(ct.RAW) if len(r) == 1}
    for t, c, d in c1.TERMS:
        if all(q in own for q in t):
            tab[tuple(sorted(own[q] for q in t))] = c * (1.12 if d == 4 else 1)
    on = [*N37, "104.0"]
    X = {t: {n: abs(v) for n, v in stored(t)[1].items()} for t in TAGS}
    push = {t: 2 * .3 * 2.5035**9 / 64 * np.prod([x[n] for n in "3.0 48.0 52.0 61.1 109.0".split()])**2 * x["104.0"] for t, x in X.items()}
    print("push on 104.0", push)
    pairs = set()
    for w, c in tab.items():
        if "104.0" in w and abs(c) > 1e-6:
            r = list(w)
            r.remove("104.0")
            off = [n for n in r if n not in on]
            if len(off) <= 2 and all(n in lab.at for n in r):
                print("   F(104.0) has", " ".join(r), f"coefficient {c:.3f}, off: {off}", {t: f"product of the two {push[t] / abs(c) / np.prod([x[n] for n in r if n in x]):.1e}" for t, x in X.items()})
                if len(off) == 2:
                    pairs.add(tuple(off))
    for p in sorted(pairs):
        use, eq = [*on, *p], defaultdict(list)
        for k in range(2, int(top)):
            z = listing(lab, use, [n for n in lab.name if n not in use], k) | listing(lab, use, [None], k + 1)
            for g, rows in z.items():
                for r in rows:
                    w = [use[i] for i in r]
                    if not set(p) & set(w) or not ct.allowed([ct.NAME.index(q) for q in ([g] if g else []) + w], 0) or (k < 4 and abs(tab.get(tuple(sorted([*w, *([g] if g else [])])), 0)) < 1e-6):
                        continue
                    if g:
                        eq[g].append(" ".join(w))
                    else:
                        for q in set(w):
                            y = list(w)
                            y.remove(q)
                            eq[q].append(" ".join(y))
        have = set(system()[0])
        lone = {g: z[0] for g, z in eq.items() if len(z) == 1 and g not in have}
        print("pair", p, "| D: charges of the two in the span of the 38:", c1.rank(c1.Q[[ct.RAW[ct.NAME.index(n)][0] for n in on]]) == c1.rank(c1.Q[[ct.RAW[ct.NAME.index(n)][0] for n in use]]), "| equations touched", len(eq), "| new ones with ONE product", lone, "| of the two themselves", {g: eq.get(g, [])[:4] for g in p}, flush=True)


def table():
    import core_review1 as c1
    import core_review1_terms as ct
    own = {r[0]: ct.NAME[j] for j, r in enumerate(ct.RAW) if len(r) == 1}
    return {tuple(sorted(own[q] for q in t)): c * (1.12 if d == 4 else 1) for t, c, d in c1.TERMS if abs(c) > 1e-6 and all(q in own for q in t)}


def ten(top="8"):
    """the new equations of ten fields, F(33.0) and F(0.1): which single small value could balance them, and the equations that value opens, to TOP fields"""
    import core_review1_terms as ct
    lab, tab, on, have = Labels(), table(), [*N37, "104.0"], set(system()[0])
    X = {t: {n: abs(v) for n, v in stored(t)[1].items()} for t in TAGS}
    size = {"33.0": (8.0e-6, 1.4e-5), "0.1": (3.6e-6, 3.5e-6)}            # from `pushes`, coefficient 0.3
    who = defaultdict(list)
    for g, p in size.items():
        for w, c in tab.items():
            if g in w:
                r = list(w)
                r.remove(g)
                off = [n for n in r if n not in on]
                if len(off) == 1 and off[0] in lab.at:
                    v = [q / abs(c) / np.prod([X[t][n] for n in r if n in on]) for q, t in zip(p, TAGS, strict=True)]
                    who[off[0]].append((g, " ".join(r), [f"{q:.0e}" for q in v]))
    for n, z in who.items():
        use, lone = [*on, n], defaultdict(list)
        for k in range(2, int(top)):
            for g, rows in listing(lab, use, [q for q in lab.name if q not in use], k, 38).items():
                for r in rows:
                    w = [use[i] for i in r]
                    if ct.allowed([ct.NAME.index(q) for q in [g, *w]], 0) and (k > 3 or tuple(sorted([g, *w])) in tab):
                        lone[g].append((k + 1, " ".join(w)))
            for r in listing(lab, use, [None], k + 1, 38)[None]:
                if ct.allowed([ct.NAME.index(use[i]) for i in r], 0):
                    lone["all on"].append((k + 1, " ".join(use[i] for i in r)))
        print(n, "in", z, "| opens", {g: (len(v), v[0]) for g, v in lone.items() if g not in have and g not in size}, "| enters solved equations", sorted(g for g in lone if g in have), flush=True)


def long(top="16"):
    """products with every field on made only of the fields above 0.15 at P1 with 104.0 = 0.05, any order to TOP: does the series fall?"""
    from math import factorial

    import core_review1_terms as ct
    lab, X = Labels(), {t: {n: abs(v) for n, v in stored(t)[1].items()} for t in TAGS}
    on = [n for n in N37 if X[TAGS[0]][n] > .15] + ["104.0"]
    print("fields", on)
    for k in range(9, int(top) + 1):
        z = [[on[i] for i in r] for r in listing(lab, on, [None], k)[None]]
        z = [w for w in z if ct.allowed([ct.NAME.index(q) for q in w], 0)]
        for t in TAGS if z else ():
            v = [(.3 * 2.5035**(k - 3) * np.prod([X[t][n] for n in w]) / np.prod([factorial(m) for m in Counter(w).values()]) * max(m / X[t][n] for n, m in Counter(w).items()), " ".join(w)) for w in z]
            print(k, "fields:", len(z), "products |", t, "largest push", f"{max(v)[0]:.1e}", max(v)[1], flush=True)


def forces():
    """D of the 22 charges and the 16 roots in 50 digits, generators broken, the charge left, exact ranks, neutral fields that get a mass from W to four fields"""
    import core_review1 as c1
    import core_review1_terms as ct
    import mpmath as mp
    mp.mp.dps = 50
    tr = c1.Q.sum(0)
    for tag in TAGS:
        z, _ = stored(tag)
        x = {ct.RAW[ct.NAME.index(n)][0]: mp.exp(mp.mpc(a, b)) for n, (a, b) in zip(z["names"], z["log values"], strict=True)}
        assert list(x) == z["raw"]
        for lab, y in (("38 values", {j: v for i, (j, v) in enumerate(x.items()) if z["names"][i] not in SMALL}), ("with the three small ones", x)):
            d = [mp.fsum(int(c1.Q[j, k]) * abs(v)**2 for j, v in y.items()) / 432 + mp.mpf(int(tr[k])) / 432 / (48 * mp.pi**2) for k in range(22)]
            o = [mp.fsum(mp.mpf(e[2]) * mp.conj(y[e[0]]) * y[e[1]] for e in g if e[0] in y and e[1] in y) for _, g in c1.Q4["generators"]]
            T = c1.moved(y)
            s = np.linalg.svd(T, compute_uv=False)
            r = int((s > 1e-9 * s[0]).sum())
            print(tag, lab, "| largest |D| charges", mp.nstr(max(map(abs, d)), 2), "roots", mp.nstr(max(map(abs, o)), 2), "| generators broken", r, "of", len(T), f"(smallest {s[r - 1]:.1e}, next {s[r]:.0e})")
        q = c1.Q[list(x)]
        null = np.array([[int(v) for v in r] for r in q], float)
        u, s, v = np.linalg.svd(null)
        left = v[int((s > 1e-9 * s[0]).sum()):]
        have = np.array([*(c1.GRAM @ c1.SM.T).T, c1.GRAM @ np.array([float(t) for t in c1.YF])])
        both = np.linalg.matrix_rank(np.r_[left, have], tol=1e-6 * abs(have).max())
        print("   exact rank of the charges on", c1.rank(q), "| charges left", len(left), "| those of colour (2), weak (1), hypercharge (1):", np.linalg.matrix_rank(have), "| together", both)


def absorb():
    """each group of new products with every field on: the part of its push that no field that is off can take (columns of the exact mass matrix at the point), and the masses there"""
    import core_review1_terms as ct
    eq, _, _ = system()
    names = [*N37, "104.0"]
    for tag in TAGS:
        _, x = stored(tag)
        v = np.array([x[n] for n in names])
        J, rows = [], [g for g in eq]
        for g in rows:
            J.append([sum(c * r.count(i) * np.prod([v[k] for k in r]) / v[i] for _, c, r in eq[g]) for i in range(38)])
        J = np.array(J)
        u, s, w = np.linalg.svd(J)
        print(tag, "masses of the fields off against the fields on, string units:", [f"{t:.1e}" for t in s], "x 1.36e18 GeV")
        k = int((s > 1e-12).sum())
        G = {"r9, nine": ["3.0 10.1 35.1 48.0 60.0 80.0 80.0 95.0 118.0"], "B, ten": ["3.0 35.1 48.0 56.0 59.1 60.0 115.1 118.0 123.0 131.0", "3.0 35.1 48.0 56.0 59.2 60.0 115.0 118.0 123.0 131.0"],
             "eleven, first": ["2.0 3.0 10.1 28.0 48.0 52.0 60.0 61.1 80.0 109.0 131.0"], "eleven, second": ["2.0 3.0 48.0 52.0 60.0 61.1 69.0 80.0 101.2 109.0 131.0", "2.0 3.0 48.0 52.0 60.0 61.1 69.1 80.0 101.1 109.0 131.0"],
             "twelve, its partner": ["2.0 3.0 28.0 48.0 48.0 52.0 60.0 61.1 101.1 109.0 115.1 131.0", "2.0 3.0 28.0 48.0 48.0 52.0 60.0 61.1 101.2 109.0 115.0 131.0"], "twelve, with 104.0": ["3.0 3.0 48.0 48.0 52.0 52.0 61.1 61.1 109.0 109.0 104.0 104.0"]}
        for lab, z in G.items():                                      # relative sign of the two halves: the hidden invariant; at the points they add
            f = np.zeros(38, complex)
            for q in z:
                r = [names.index(n) for n in q.split()]
                c = Counter(r)
                p = float(np.sign(ct.tensor([ct.NAME.index(n) for n in q.split()], 0)[0])) * (.22 if "ten" in lab else .3) * 2.5035**(len(r) - 3) / np.prod([2. for m in c.values() if m == 2] or [1.]) * np.prod(v[r])
                for i, m in c.items():
                    f[i] += m * p / v[i]
            a = w[:k].conj() @ f
            use = abs(a) / s[:k] < .05                               # a field that is off may take it only with a value under 0.05, the size of the smaller fields that are on
            rest = f - w[:k][use].T @ a[use]
            g = np.linalg.norm(rest)
            print(f"   {lab:22} push {np.linalg.norm(f):.1e} | part no field that is off can take with a value under 0.05 {g:.1e}, mostly on {names[int(abs(rest).argmax())]} | if nothing longer mends it: sqrt F = {g**.5 * 1.36e18:.0e} GeV, F / (sqrt 3 M_P) = {g * 1.36e18**2 / 3**.5 / 2.435e18:.0e} GeV")


KIND = {"ued": ("u", "e", "db"), "udd": ("u", "d", "d"), "QQd": ("Q", "Q", "db"), "QLd": ("Q", "L", "d"), "uude": ("u", "u", "d", "e"), "QQQL": ("Q", "Q", "Q", "L")}


def charged(K="8"):
    """masses of the Q, d, e, L pairs and the couplings that change baryon number, products of the 41 fields to K values (couplings: 6); run with EXTRA="104.0 94.1 87.1 124.0" """
    import core_review1_terms as ct
    ct.BLOCK.update(KIND)
    t0, out = time.time(), {}
    for b in ("Q", "d", "e", "L", *KIND):
        for k in range((int(K) if b in "QdeL" else 6) + 1):
            for f in ct.entries(b):
                if (b in ("udd", "QQd", "uude") and f[1 if b == "udd" else 0] >= f[2 if b == "udd" else 1]) or (b == "QQQL" and not f[0] <= f[1] <= f[2]):
                    continue
                if r := ct.products(f, k):
                    out[b, f, k] = r
        print(b, "products", sum(len(v) for q, v in out.items() if q[0] == b), f"{time.time() - t0:.0f} s", flush=True)
    (WORK / "charged.pkl").write_bytes(pickle.dumps(([ct.NAME[j] for j in ct.ON], out)))


def floor(tag=TAGS[0], draws="64", size=".3"):
    """least m_S that the proton asks: every heavy d pair exchanged, both orders, and the direct four-field terms; u u d e and Q Q Q L"""
    import core_review1_terms as ct
    from a2cubed_5_proton import LIMIT
    ct.BLOCK.update(KIND)
    on, lst = pickle.loads((WORK / "charged.pkl").read_bytes())
    x = pickle.loads((WORK / "again.pkl").read_bytes())[tag] if "equations" in tag else stored(tag)[1]
    x, at, MS = np.array([x[n] for n in on]), {t: {j: i for i, j in enumerate(ct.OF[t])} for t in ct.OF}, 1.12 * 1.217e18
    null = lambda m: (lambda u, s, v: v[int((s > 1e-13 * s[0]).sum()):].conj().T)(*np.linalg.svd(m))
    res = []
    for seed in range(int(draws)):
        A, dr = {b: np.zeros([len(ct.OF[t]) for t in ct.BLOCK[b]], complex) for b in ("Q", "d", "e", "L", *KIND)}, {}
        for (b, f, k), rows in lst.items():
            i = tuple(at[t][j] for t, j in zip(ct.BLOCK[b], f, strict=True))
            for r in rows:
                g = [*f, *(ct.ON[q] for q in r)]
                if len(g) <= 4:
                    c = ct.exact(b, f, r)
                else:
                    ids = (tuple(ct.C[j][0] for j in f), tuple(sorted(ct.C[j][0] for j in g[len(f):])))
                    v = ct.tensor(g, len(f))
                    if ids not in dr:
                        q = np.random.default_rng([seed, *ids[0], *ids[1]])
                        dr[ids] = float(size) * (q.normal(size=len(v)) + 1j * q.normal(size=len(v))) / 2**.5 * 2.5035**(len(g) - 3)
                    c = v @ dr[ids] / abs(ct.invariants(*ids)[1]).max()
                c *= np.prod(x[list(r)])
                if b in ("udd", "QQd"):                               # antisymmetric in d d and Q Q for the colour component read off
                    A[b][i] += c
                    j = (i[0], i[2], i[1]) if b == "udd" else (i[1], i[0], i[2])
                    A[b][j] += -c if b == "udd" else c
                elif b == "uude":
                    A[b][i] += c
                    A[b][i[1], i[0], i[2], i[3]] -= c
                elif b == "QQQL":
                    for o in set(itertools.permutations(i[:3])):
                        A[b][(*o, i[3])] += c
                else:
                    A[b][i] += c
        il, ih = [at["L"][ct.NAME.index(n)] for n in ct.LIGHT["L"]], [i for i, j in enumerate(ct.OF["H"]) if ct.NAME[j] not in ct.HB]
        lt = {t: null(A[t]) for t in "Qde"}
        lt["L"] = np.zeros((len(ct.OF["L"]), 0), complex)
        n = null(A["L"][np.ix_(ih, il)])
        lt["L"] = np.zeros((len(ct.OF["L"]), n.shape[1]), complex)
        lt["L"][il] = n
        w = np.linalg.svd(A["d"], compute_uv=False)
        M = np.linalg.pinv(A["d"], rcond=1e-13).T
        ue, ud = np.einsum("aeh,ej->ajh", A["ued"], lt["e"]), np.einsum("adh,dj->ajh", A["udd"], lt["d"])
        a = np.einsum("ijh,hg,klg->ijkl", ue, M, ud)
        a = (a - a.transpose(2, 1, 0, 3)) / 2 + np.einsum("abcd,ck,dl->albk", A["uude"], lt["d"], lt["e"])
        qq, ql = np.einsum("abh,ai,bj->ijh", A["QQd"], lt["Q"], lt["Q"]), np.einsum("abh,ai,bj->ijh", A["QLd"], lt["Q"], lt["L"])
        q4 = np.einsum("ijh,hg,klg->ijkl", qq, M, ql) + np.einsum("abcd,ai,bj,ck,dl->ijkl", A["QQQL"], lt["Q"], lt["Q"], lt["Q"], lt["L"], optimize=True)
        F = lambda k: (k * 3e3 / MS / LIMIT / 16 / np.pi**2)**.5
        res.append((F(abs(a).max()), F(abs(q4).max()), w[-1] * MS, *(v.shape[1] for v in lt.values()), abs(np.einsum("abcd,ck,dl->albk", A["uude"], lt["d"], lt["e"])).max(), abs(a).max(), len(w)))
    z = np.array(res)
    m = z[:, :2].max(1)
    pc = lambda v: " ".join(f"{t:.2g}" for t in np.percentile(v, [0, 16, 50, 84, 100]))
    print(tag, "draws", draws, "size", size, "| light Q d e L", set(map(tuple, z[:, 3:7].astype(int).tolist())), "| lightest d pair, GeV", pc(z[:, 2]), "| k of u u d e", pc(z[:, 8]), "direct part", pc(z[:, 7]))
    print("   floor, GeV (least, 16, 50, 84 per cent, largest): u u d e", pc(z[:, 0]), "| Q Q Q L", pc(z[:, 1]), "| draws under 1.0e8 (central), 1.5e8 (one error), 2.4e8 (two):", [int((m < c).sum()) for c in (1e8, 1.5e8, 2.4e8)], "of", len(m))


def again(draws="6"):
    """the two points solved again, F to eight fields and D, with OTHER draws of the 28 drawn coefficients of the equations -> WORK/again.pkl"""
    import core_review1 as c1
    from scipy.optimize import least_squares
    out = {}
    for seed in range(int(draws)):
        eq, _, p = system(seed)
        use = [g for g in eq if g not in ("87.1", "124.0")]
        ix = np.array([i for i, g in enumerate(use) for _ in eq[g]])
        co, e = np.array([c for g in use for _, c, _ in eq[g]]), np.array([np.bincount(r, minlength=37) for g in use for *_, r in eq[g]], float)
        for tag in TAGS:
            z, x = stored(tag)
            y0 = np.array([[np.log(abs(x[n])), np.angle(x[n])] for n in N37]).T.ravel()
            tr = p.tr + np.r_[c1.Q[z["raw"][40]] / 432 * abs(x["104.0"])**2, np.zeros(len(p.tr) - 22)]

            def fun(y, pull):
                v = np.exp(y[:37] + 1j * y[37:])
                w = co * np.exp(e @ (y[:37] + 1j * y[37:]))
                f = np.zeros(len(use), complex)
                np.add.at(f, ix, w)
                f /= np.bincount(ix, abs(w), len(use))
                D = np.einsum("i,aij,j->a", v.conj(), p.A, v) + tr
                return np.concatenate([f.real, f.imag, 30 * D.real, 30 * D.imag, pull * (y - y0)])
            y = y0
            for pull in (.01, 0.):
                o = least_squares(fun, y, args=(pull,), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=80)
                y = o.x
            m = np.exp(y[:37] - y0[:37])
            v = {n: np.exp(y[i] + 1j * y[37 + i]) for i, n in enumerate(N37)}
            q = {g: sum(c * np.prod([v[N37[i]] for i in r]) for _, c, r in eq[g]) / v["111.0"] for g in ("87.1", "124.0")}
            v |= {"94.1": x["94.1"], "87.1": -q["124.0"], "124.0": -q["87.1"], "104.0": x["104.0"]}
            out[f"{tag} equations {seed}"] = v
            print(f"{tag} equations {seed} | cost {2 * o.cost:.0e} | values moved {m.min():.2f} to {m.max():.2f} | 119.0 {abs(v['119.0']):.4f} 80.0 {abs(v['80.0']):.3f}", flush=True)
    (WORK / "again.pkl").write_bytes(pickle.dumps(out))


def running(tag=TAGS[0], cases="1.5e8,3e3 1e8,3e3"):
    """one loop: alpha at M_Z, Standard Model to the gauginos and higgsinos, these to m_S, the rest to the string scale 5.27e17 g; pairs at the masses of the stored draws within a factor f, never under m_S;
    least largest miss of the three 1/alpha at the string scale over the string strength, a CONTINUOUS number; TIED: octet and weak triplet moved by one factor"""
    from scipy.optimize import linprog, minimize_scalar
    z = stored(tag)[0]
    lev = np.array([10 / 3, 2., 2.])
    a = np.array([127.95 * (1 - .23122), 127.95 * .23122, 1 / .1180])
    b = {"SM": np.array([41 / 6, -19 / 6, -7]), "light": np.array([15 / 2, -7 / 6, -5]), "all": np.array([11., 1., -3.])}
    beta = {"Q": (1 / 3, 3, 2), "d": (2 / 3, 0, 1), "e": (2, 0, 0), "L": (1, 1, 0), "8": (0, 0, 3), "W": (0, 2, 0)}
    for case in cases.split():
        ms, mg = map(float, case.split(","))
        for f, tied in ((1, False), (1.1, False), (1.2, False), (1.3, False), (1.5, False), (2, False), (3, False), (3, True)):
            v = []
            for r in z["draws"]:
                pairs = [(k, m) for k in "QdeL" for m in r[k]] + [("8", r["8"][0]), ("W", r["W"][0])]
                P, m, n = np.array([beta[k] for k, _ in pairs]).T / 2 / np.pi, np.array([m for _, m in pairs]), len(pairs)

                def miss(x, P=P, m=m, n=n, f=f, tied=tied):             # x = 4 pi / g^2
                    top = 5.27e17 * (4 * np.pi / x)**.5
                    low = a - (b["SM"] * np.log(mg / 91.19) + b["light"] * np.log(ms / mg) + b["all"] * np.log(top / ms)) / 2 / np.pi - x * lev
                    lo, hi = np.log(top / np.clip(m * f, ms, top)), np.log(top / np.clip(m / f, ms, top))
                    if f == 1:                                          # the pairs lower nothing and add: 1/alpha_string = low + sum
                        return abs(low - P @ lo).max()
                    e = np.zeros((1, n + 1))
                    e[0, n - 2:n] = 1, -1
                    o = linprog(np.r_[np.zeros(n), 1], A_ub=np.r_[np.c_[P, -np.ones(3)], np.c_[-P, -np.ones(3)]], b_ub=np.r_[low, -low], bounds=[*zip(lo, hi, strict=True), (0, None)], **({"A_eq": e, "b_eq": [np.log(m[-1] / m[-2])]} if tied else {}))
                    return o.fun if o.success else 9.
                g = np.arange(6, 20, 1.)
                x0 = g[np.argmin([miss(x) for x in g])]
                v.append(minimize_scalar(miss, bounds=(x0 - 1, x0 + 1), method="bounded", options={"xatol": 2e-3}).fun)
            print(tag, f"m_S {ms:.1e} gauginos {mg:.0e} | factor {f}{' octet and triplet together' if tied else ''} | miss {min(v):.2f} to {max(v):.2f}, draws under 0.5: {sum(t < .5 for t in v)} of {len(v)}", flush=True)


def higgs():
    """largest m_S that gives the measured Higgs mass, gauginos and higgsinos at 3 TeV: against tan(beta) and stop mixing (equations of core_m1scale.py, two loops below 3 TeV, one above)"""
    import core_m1scale as h
    from scipy.optimize import brentq
    L = 1 / 16 / np.pi**2
    base = h.gap

    def top(tb, mix=0., mt=172.60, mf=3e3):                              # mixing: lambda |H|^4 moves by 3 y_t^4 L (X - X^2 / 12), X = (A - mu cot b)^2 / m_S^2, at most 3 at X = 6
        def f(t):
            from e6_high_scale import standard
            y = standard(mt, 125.13, .1180)(np.log(10**t))[3]
            return base(10**t, mf, 125.13, tb, mt, .1180) - 3 * y**4 * L * (mix - mix**2 / 12)
        g = np.arange(3.7, 9.6, .4)
        v = [f(t) for t in g]
        return next((10**brentq(f, g[i - 1], g[i], xtol=.01) for i in range(1, len(g)) if v[i] < 0 < v[i - 1]), None)
    for tb in (1., 1.1, 1.2, 1.5, 2., 3.):
        print(f"tan beta {tb}: largest m_S, no mixing {top(tb) or 0:.1e} | top mass two errors down (172.06) {top(tb, mt=172.06) or 0:.1e} | mixing X = 1 {top(tb, 1.) or 0:.1e}, X = 6 {top(tb, 6.) or 0:.1e} GeV", flush=True)


def coefficient():
    """closed form of the three-field numbers: two fields in odd sectors and one with momentum p odd under the exchange, sqrt 2 x 2^-(p_left^2 + p_right^2); 1 if p = 0"""
    import core_review1 as c1
    import core_review1_terms as ct
    st, out = {}, Counter()
    for j, (i, _) in enumerate(ct.C):
        for w in itertools.product(range(3), repeat=3):
            z = tuple((ct.W[j] - np.array(w) @ ct.SM).tolist())
            o = ct.MU[i]["odd of every weight"].get(z)
            s = ct.STATE.get((*z, *(-ct.RB[j]).tolist()), [])
            if o is not None and len(s) == 1:
                st[s[0]] = ct.SEC[j, 0] % 2, np.array(o[0])

    def p2(o):                                                        # right side, planes 1 and 2: coordinates on two weights of A2, (a, -a) has length 6 a^2
        return float(o[:22] @ ct.G @ o[:22]) / 432**2, float(sum(6 * (int(o[22 + 2 * i]) / 72)**2 for i in (0, 1)))
    j = ct.RAW[ct.NAME.index("104.0")][0]
    print("104.0: odd momentum squared, left and right", p2(st[j][1]), "-> 2^(1/2) x 2^-(sum) =", round(2**.5 * 2**-sum(p2(st[j][1])), 5))
    for t, x, d in c1.TERMS:
        if d == 3 and all(q in st for q in t) and sum(st[q][0] for q in t) == 2:
            q = sum(p2(next(st[q][1] for q in t if not st[q][0])))
            out[round(q, 3), round(abs(x), 4), round(1. if q < 1e-9 else 2**(.5 - q), 4)] += 1
    print("(odd momentum squared, table, closed form): how many", dict(out))


def control():
    """my linear rules against the whole table of W to four fields, and against the second program for the 37 fields"""
    import core_review1 as c1
    import core_review1_terms as ct
    lab = Labels()
    own = {r[0]: ct.NAME[j] for j, r in enumerate(ct.RAW) if len(r) == 1 and ct.TYPE[j] == "1"}
    c = Counter()
    for t, x, _ in c1.TERMS:
        if abs(x) > 1e-6 and all(i in own for i in t):
            ix = [lab.at[own[i]] for i in t]
            c[not lab.w[ix].sum(0).any() and lab.right(ix)] += 1
    print("non-zero neutral products of the exact table: allowed by my rules", c[True], "forbidden", c[False])
    for k in range(2, 8):
        z = listing(lab, N37, [n for n in lab.name if n not in N37], k)
        a = {(g, r) for g, v in z.items() for r in v}
        at = {ct.NAME[j]: i for i, j in enumerate(ct.ON)}
        b = {(ct.NAME[g], tuple(sorted(N37.index(ct.NAME[ct.ON[i]]) for i in r))) for g in ct.NEU if g not in ct.ON for r in ct.products([g], k)}
        print(k + 1, "fields, 37 on: mine", len(a), "| second program", len(b), "| in his and not in mine", len(b - a), "| only in mine (his extra rules: reversed labels, hidden invariants)", len(a - b), len(at), flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
