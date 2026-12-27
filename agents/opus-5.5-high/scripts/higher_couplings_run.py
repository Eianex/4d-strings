# ruff: noqa: E501
r"""All quartic coefficients of W in content 28 (or another a2cubed content with one twist state), with controls.

Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE fields ROW OUT.pkl     (needs PYTHONPATH=src too)
     PYTHONPATH=... python FILE quartic FIELDS.pkl OUT.json
     PYTHONPATH=... python FILE quintic FIELDS.pkl OUT.json      (zero twist fields: closed form; two: Monte Carlo,
                                                                  one monomial per multiplet class; four: not done)
"""

import itertools
import json
import pickle
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np

LAM = float(mp.gamma(mp.mpf(1) / 3) ** 3 / mp.gamma(mp.mpf(2) / 3) ** 3 / 2 / mp.sqrt(3))


def export(row, out):
    import a2cubed_rules as ru

    fl = ru.Fields(int(row))
    m = fl.m
    rows = [(f.n, np.array(f.charge), np.array(f.odd), f.pr, f.ro, f.r, f.lab) for f in fl.f]
    vec = [(pl, pr) for g, pl, pr, r, lv, w in ru.states(m, 1.0) if lv == 0]
    terms = {3: ru.cubic(fl), 4: allowed(fl, 4), 5: allowed(fl, 5)}
    pickle.dump({"f": rows, "gram": fl.lat.gram, "nu": fl.lat.nu, "gr": m.gr, "sig": m.sig, "s": fl.s, "vec": vec,
                 "d": m.d, "terms": terms, "levels": sorted({f.lev for f in fl.f})}, open(out, "wb"))
    print("fields", len(rows), "d", m.d, {k: len(v) for k, v in terms.items()})


def allowed(fl, n):
    """Monomials of n fields that pass every rule of a2cubed_rules (hash join on the charge)."""
    q = np.array([f.charge for f in fl.f], dtype=np.int64)
    w = np.random.default_rng(5).integers(-(2**62), 2**62, q.shape[1])
    with np.errstate(over="ignore"):
        h = q @ w
        a = np.array(list(itertools.combinations_with_replacement(range(len(q)), n // 2)))
        b = np.array(list(itertools.combinations_with_replacement(range(len(q)), n - n // 2)))
        ha, hb = h[a].sum(1), h[b].sum(1)
    o = np.argsort(hb, kind="stable")
    lo, hi = np.searchsorted(hb[o], -ha), np.searchsorted(hb[o], -ha, "right")
    out = set()
    for i in np.flatnonzero(hi > lo):
        for j in o[lo[i]: hi[i]]:
            t = tuple(sorted((*a[i].tolist(), *b[j].tolist())))
            if t not in out and fl.allowed(t):
                out.add(t)
    return sorted(out)


class Ward:
    """Root generators acting on the fields, phases included."""

    def __init__(self, amp, vecs):
        self.amp, al = amp, amp.al
        self.al = al
        self.gen, seen = [], set()
        comp = {}
        for i in range(len(al.fields)):
            if not al.tw[i]:
                for n, _, w in amp.terms(i, -1, 0, True):
                    comp[tuple(n.tolist())] = i, w
        kets = {tuple(np.round(al.vec(i)).astype(int)): i for i in amp.T}
        for pl, _ in vecs:
            v = np.zeros(34)
            v[:22] = 432 * pl
            key = min(tuple(np.round(v)), tuple(np.round(v @ al.N)))
            if key in seen:
                continue
            seen.add(key)
            k = al.coef(v)
            mov = np.abs(v @ al.N - v).max() > 1e-6
            lst = [(k, v, Fr(0))] + ([(al.coef(v @ al.N), v @ al.N, al.eta(k))] if mov else [])
            norm = 2**-0.5 if mov else 1.0
            assert mov or al.eta(k) == 0
            r = defaultdict(complex)                           # r[j, i]: V i = r[j, i] j
            for i in range(len(al.fields)):
                if al.tw[i]:
                    b = al.vec(i)
                    e = al.e(v)
                    j = kets.get(tuple(np.round(b + e).astype(int)))
                    if j is not None:
                        o = v - e
                        x = al.ip(e, b) - al.ip(o, o) / 2
                        assert abs(x + 1) < 1e-6, x
                        r[j, i] = complex(e1f(al.c(k, b))) * 2 ** -al.ip(o, o) * norm * len(lst)
                    continue
                acc = defaultdict(complex)
                for n, _, w in amp.terms(i, -1, 0, True):
                    for kk, _, ph in lst:
                        t = tuple((n + kk).tolist())
                        if t in comp:
                            assert round(n @ al.g @ kk) == -1
                            acc[comp[t][0], t] += complex(w) * complex(e1f(ph)) * (-1) ** al.eps(kk, n) * norm
                for (j, t), z in acc.items():
                    z = z / complex(comp[t][1])
                    if (j, i) in r:
                        assert abs(r[j, i] - z) < 1e-9, "image parts differ"
                    r[j, i] = z
            self.gen.append(dict(r))

    def violation(self, coef):
        """Largest |sum over slots of R_(j i) D_(... j ...)| for the symmetric tensor D."""
        worst, checks = 0.0, 0
        for r in self.gen:
            up = defaultdict(list)
            for (j, i), z in r.items():
                up[j].append((i, z))
            tot = defaultdict(complex)
            for m, z in coef.items():
                for j in set(m):
                    for i, w in up[j]:
                        t = list(m)
                        t.remove(j)
                        t = tuple(sorted((*t, i)))
                        tot[t] += w * z * t.count(i)             # slots of i that can come from j
            worst = max([worst, *map(abs, tot.values())])
            checks += len(tot)
        return worst, checks


def e1f(x):
    return np.exp(2j * np.pi * float(x))


def quartics(path, out):
    import higher_couplings_amplitude as h

    mp.mp.dps = 30
    d = pickle.load(open(path, "rb"))
    amp = h.Amplitude(d)
    al = amp.al
    t0 = time.time()
    c3 = {t: complex(amp.cubic(t)) for t in d["terms"][3]}
    s = mp.mpf("1e-10")
    lam, spread, pieces = {}, 0.0, {}
    for q in d["terms"][4]:
        tw = [i for i in q if al.tw[i]]
        ev = [i for i in q if not al.tw[i]]
        if len(tw) == 4:
            v = []
            for c in q if sum(al.nodd) < 10 else q[:2]:           # which field is in picture 0
                r = list(q)
                r.remove(c)
                for cut in (14.0, 18.0):                          # truncation of the lattice sum; error measured by crossing
                    f = h.FourTwist(amp, (r[0], r[1], c, r[2]), cut)
                    z, err = f.integral()
                    if err < 1e-5:
                        break
                assert err < 1e-5
                v.append(z * f.weight)
            k = -1
        else:
            if tw:
                orders = [(*tw, *ev), (tw[1], tw[0], ev[1], ev[0])]
            else:
                orders = [q, (q[1], q[2], q[3], q[0]), (q[3], q[1], q[0], q[2]), (q[2], q[0], q[1], q[3])]
            v = []
            for o in orders:
                for y in (s * 7 / 10, -3 * s):
                    z, k = amp.quartic(o, s, y)
                    v.append(complex(z))
        spread = max(spread, max(abs(x - v[0]) for x in v))
        lam[q] = v[0] / 2 / np.pi
        pieces[q] = k
    print("seconds", round(time.time() - t0, 1), "spread over pictures, positions, directions", spread)
    w = Ward(amp, d["vec"])
    print("generators", len(w.gen), "Ward violation (value, equations): cubic", w.violation(c3), "quartic", w.violation(lam))
    bad = dict(lam)
    first = next(t for t, z in lam.items() if abs(z) > 0.1 and any(j in t for g in w.gen for j, _ in g))
    bad[first] = -bad[first]
    print("control, one sign changed:", w.violation(bad))
    group = multiplets(w, len(al.fields))
    cls = defaultdict(list)
    for t in lam:
        cls[tuple(sorted(group[i] for i in t))].append(t)
    level = lambda z: None if abs(z) < 1e-5 else 6 * np.log2(abs(z) / LAM)  # noqa: E731
    lv = {t: level(z) for t, z in lam.items()}
    assert all(x is None or abs(x - round(x)) < 1e-4 for x in lv.values())
    kinds = Counter((sum(al.tw[i] for i in t), None if x is None else round(x)) for t, x in lv.items())
    print("(twist fields, n of 2^(n/6)): monomials", sorted(kinds.items(), key=str))
    mixed = [c for c, ts in cls.items() if len({lv[t] is None for t in ts}) > 1]
    top = [max(abs(lam[t]) for t in ts) for ts in cls.values()]
    good = np.array([x for x in top if x > 1e-5])
    res = {
        "fields": len(al.fields), "monomials": len(lam), "zero monomials": sum(x is None for x in lv.values()),
        "zero monomials without any allowed picture change": sum(lv[t] is None and pieces[t] == 0 for t in lam),
        "classes": len(cls), "zero classes": int(len(top) - len(good)),
        "classes with zero and non-zero monomials": len(mixed),
        "largest |lambda| per class: min, quartiles, max": np.round(np.percentile(good, [0, 25, 50, 75, 100]), 5).tolist(),
        "unit Lambda = Gamma(1/3)^3 / (2 sqrt3 Gamma(2/3)^3)": LAM,
    }
    print(json.dumps(res, indent=1))
    names = ["".join(map(str, f[4])) for f in al.fields]
    del names
    json.dump({"note": __doc__.split("\n")[0] + " W = g_st sum C3 phi^3/sym + g_st^2 sqrt(alpha') sum lambda phi^4/sym, lambda = sign Lambda 2^(n/6); field numbers in the order of a2cubed_rules.Fields(row) (for row 28, that of a2cubed_28_momenta.json); [fields, sign, n], n null for zero. C3: [fields, value].",
               "summary": res,
               "lambda": [[list(map(int, t)), 0 if lv[t] is None else phase(lam[t]), None if lv[t] is None else round(lv[t])] for t in sorted(lam)],
               "C3": [[list(map(int, t)), round(phase(z) * abs(z), 8)] for t, z in sorted(c3.items())]},
              open(out, "w"), separators=(",", ":"))


def quintics(path, out, samples=1000000):
    import higher_couplings_amplitude as h
    import higher_couplings_five as five
    import higher_couplings_mc as mc

    mp.mp.dps = 30
    d = pickle.load(open(path, "rb"))
    amp = h.Amplitude(d)
    al = amp.al
    f = five.Five(amp)
    group = multiplets(Ward(amp, d["vec"]), len(al.fields))
    num = Counter(sum(al.tw[i] for i in t) for t in d["terms"][5])
    exact, spread = [], 0.0
    for q in d["terms"][5]:
        if any(al.tw[i] for i in q):
            continue
        v = []
        for o in (q, (q[2], q[4], q[1], q[0], q[3])):
            z = (f.amplitude(o)[0] + f.amplitude(o, eps=-1e-6)[0]) / 2 / (2 * mp.pi) ** 2
            v.append(complex(z).real)
        spread = max(spread, abs(v[0] - v[1]))
        exact.append([list(map(int, q)), round(v[0], 7) + 0.0])
    size = np.abs([x for _, x in exact])
    print("0 twist fields", len(exact), "zero", int((size < 1e-6).sum()), "spread", spread, "sizes",
          np.round(np.percentile(size[size > 1e-6], [0, 25, 50, 75, 100]), 4).tolist(), flush=True)
    seen, two = {}, []
    for q in d["terms"][5]:
        if sum(al.tw[i] for i in q) == 2:
            seen.setdefault(tuple(sorted(group[i] for i in q)), q)
    for q in seen.values():
        o, m = mc.best(amp, q)
        if m is None:
            two.append([list(map(int, q)), 0.0, 0.0])                       # exact zero: no picture change is possible
        elif m < 0.05:
            two.append([list(map(int, q)), None, None])                     # no convergent picture assignment
        else:
            v, e, _, _ = mc.amplitude(amp, o, int(samples))
            two.append([list(map(int, q)), round(float(v.real), 4), round(float(e), 4)])
    v = np.array([abs(x) for _, x, e in two if e and abs(x) > 5 * e])
    res = {"terms by number of twist fields": {str(k): n for k, n in num.items()}, "2 twist fields, classes": len(two),
           "exact zeros": sum(e == 0 for *_, e in two), "compatible with zero": sum(bool(e) and abs(x) <= 5 * e for _, x, e in two),
           "not convergent": sum(e is None for *_, e in two), "sizes": np.round(np.percentile(v, [0, 16, 25, 50, 75, 84, 100]), 3).tolist()}
    print(json.dumps(res), flush=True)
    json.dump({"note": "d^5 W / (g_st^3 alpha'), canonical fields. exact: [fields, value], 1e-7; two: one monomial per class [fields, value, one sigma], Monte Carlo.",
               "summary": res, "exact, no twist fields": exact, "two twist fields": two}, open(out, "w"), separators=(",", ":"))


def phase(z):
    assert abs(z.imag) < 1e-5, z
    return 1 if z.real > 0 else -1


def multiplets(w, n):
    g = list(range(n))
    go = True
    while go:
        go = False
        for r in w.gen:
            for j, i in r:
                a = min(g[i], g[j])
                go |= g[i] != g[j]
                g[i] = g[j] = a
    return g


if __name__ == "__main__":
    {"fields": export, "quartic": quartics, "quintic": quintics}[sys.argv[1]](*sys.argv[2:])
