# ruff: noqa: E501
r"""The exact cubic and quartic coefficients of real_w.py in the labels of wide2_chosen.py, and the exact zeros of the higher terms (task real-w).

build LABELS.pkl FIELDS.pkl RAW.pkl OUT.pkl    every component (multiplet, hidden component) of allorders_labels.py as a vector over the fields of the amplitude:
        the field with the same charges, with the phase that makes the raising matrices of the labels equal to the root generators of the amplitude (higher_couplings_run.Ward);
        when several fields share the charges (zero weights of the colour octet and the weak triplet), the combinations that the colour and weak generators annihilate.
        For a component with Standard Model charge also its other colour and weak components, reached from the highest weight with the generators of the amplitude.
published FIELDS.pkl RAW.pkl PUBLISHED.json    the control: my table against data/e16b_couplings.json, fields matched by their quantum numbers.
zeros LABELS.pkl TERMS.pkl CHAR DEG MAP.pkl FIELDS.pkl OUT.json SECONDS    W monomials of degree 5..DEG of the character: picture rule (0 or 2 twist fields), level sums (4)
check LABELS.pkl TERMS.pkl CHAR DEG MAP.pkl [ZEROS.json]   control 3: the exact values of every product of multiplets lie in the span of the hidden invariants of the labels;
        and the count of W by degree: exact, zero, drawn.
Exact(c, MAP.pkl).value(f): coefficient of the monomial f (positions of e62f_set_rules.Content, tensor legs first) or None above degree 4. Effective coefficients with a
common g taken out: cubic C, quartic GST lambda, divided by the factorials of repeated fields. A term with fields with Standard Model charge: the component monomial of a
fixed pattern (first choice of components, in the order of the legs, whose charges add up to zero).
Run in agents/opus-5.5-high: PYTHONPATH=../../src;scripts python scripts/FILE ...
"""

import itertools
import json
import math
import pickle
import signal
import sys
import time
from collections import Counter, defaultdict

import numpy as np
from e62f_set_rules import Content, guard, memory

GST = 1.12


def gens(amp, d):
    """Root generators as dense matrices G[j, i] (field i -> field j) with the charge they add."""
    import higher_couplings_run as hr

    al = amp.al
    w = hr.Ward(amp, d["vec"])
    seen, es = set(), []
    for pl, _ in d["vec"]:
        v = np.zeros(34)
        v[:22] = 432 * pl
        key = min(tuple(np.round(v)), tuple(np.round(v @ al.N)))
        if key not in seen:
            seen.add(key)
            es.append(np.round(al.e(v)[:22]).astype(np.int64))
    n = len(al.fields)
    q = np.array([f[1] for f in d["f"]], dtype=np.int64)
    out = []
    for r, e in zip(w.gen, es, strict=True):
        g = np.zeros((n, n), complex)
        sig = set()
        for (j, i), z in r.items():
            g[j, i] = z
            sig.add(1 if (q[j] - q[i] == e).all() else -1 if (q[j] - q[i] == -e).all() else 0)
        assert sig <= {1} or sig <= {-1}, sig
        out.append((g, e * (sig.pop() if sig else 1)))
    return out, q


def build(labels, fields, rawp, out):
    import real_w as rw

    guard()
    amp, d, new, osc = rw.load(fields)
    assert not osc
    with open(rawp, "rb") as h:
        raw = pickle.load(h)
    c = Content(labels, 0)
    L = c.d
    gs, q = gens(amp, d)
    n = len(q)
    by = defaultdict(list)
    for k in range(n):
        by[tuple(q[k].tolist())].append(k)
    sm = np.array(L["sm"], dtype=np.int64)
    in_sm = lambda e: np.abs(sm.T @ np.linalg.lstsq(sm.T.astype(float), e.astype(float), rcond=None)[0] - e).max() < 1e-6  # noqa: E731
    smg = [(g, e) for g, e in gs if in_sm(e)]
    hid = [(g, e) for g, e in gs if not in_sm(e)]
    print("fields", n, "generators", len(gs), "of colour and weak", len(smg), "label components", len(c.comp), flush=True)
    # 1. highest-weight vector of every label component
    vec, shared = {}, defaultdict(list)
    for j in range(len(c.comp)):
        cand = by.get(tuple(c.q[j].tolist()), [])
        assert cand, ("no field with the charges of", c.name[j])
        if len(cand) == 1:
            vec[j] = {cand[0]: 1.0 + 0j}
        else:
            shared[tuple(cand)].append(j)
    stat = {"components matched to one field": len(vec), "groups of fields with equal charges": {str(k): [c.name[j] for j in v] for k, v in shared.items()}}
    for cand, js in shared.items():
        cand = list(cand)
        a = np.vstack([g[:, cand] for g, _ in smg])
        _, s, vt = np.linalg.svd(a)
        ker = vt[int((s > 1e-9).sum()):].conj()
        assert len(ker) == len(js), (len(ker), len(js), "singlets among the fields with equal charges")
        for j, u in zip(js, ker, strict=True):
            vec[j] = {k: complex(z) for k, z in zip(cand, u, strict=True) if abs(z) > 1e-12}
    # 2. phases inside every hidden multiplet: D_a E[a, b] = R[m_a, m_b] D_b
    simple = [np.array(s, dtype=np.int64) for f in L["factors"] for s in f["simple"]]
    worst, mod = 0.0, Counter()
    for i, m in enumerate(L["mult"]):
        nh = len(m["high"])
        if nh == 1:
            continue
        pos = [c.at[i, h] for h in range(nh)]
        assert all(len(vec[j]) == 1 for j in pos)
        ma = [next(iter(vec[j])) for j in pos]
        edges = []
        for r, s in enumerate(simple):
            e = c.raising(i)[r]
            for a, b in zip(*np.nonzero(e), strict=True):
                z = [g[ma[a], ma[b]] for g, eg in hid if (eg == s).all() or (eg == -s).all()]
                z = [x for x in z if abs(x) > 1e-12]
                assert len(z) == 1, (c.name[pos[a]], c.name[pos[b]], z)
                edges.append((int(a), int(b), z[0] / e[a, b]))
                mod[round(abs(z[0] / e[a, b]), 4)] += 1
        ph = {0: 1.0 + 0j}
        for _ in range(nh):
            for a, b, z in edges:
                if b in ph and a not in ph:
                    ph[a] = ph[b] * z / abs(z)
                elif a in ph and b not in ph:
                    ph[b] = ph[a] / (z / abs(z))
        assert len(ph) == nh, ("multiplet not connected", i)
        worst = max([worst, *(abs(ph[a] - ph[b] * z / abs(z)) for a, b, z in edges)])
        for h, j in enumerate(pos):
            vec[j] = {ma[h]: ph[h]}
    stat["hidden multiplets: largest mismatch of the phases around closed paths"] = float(worst)
    stat["moduli of generator of the amplitude over raising matrix of the labels"] = {str(k): v for k, v in mod.items()}
    # 3. colour and weak components of the charged ones
    comps, dims = {}, Counter()
    for j in range(len(c.comp)):
        if c.type[j] == "1":
            continue
        v0 = np.zeros(n, complex)
        for k, z in vec[j].items():
            v0[k] = z
        found, order, queue = {tuple(c.q[j].tolist()): v0}, [tuple(c.q[j].tolist())], [tuple(c.q[j].tolist())]
        while queue:
            w0 = queue.pop(0)
            for g, e in smg:
                v1 = g @ found[w0]
                nv = np.linalg.norm(v1)
                key = tuple((np.array(w0) + e).tolist())
                if nv > 1e-9 and key not in found:
                    found[key] = v1 / nv
                    order.append(key)
                    queue.append(key)
        comps[j] = [(w0, {int(k): complex(found[w0][k]) for k in np.flatnonzero(np.abs(found[w0]) > 1e-12)}) for w0 in order]
        dims[c.type[j], len(order)] += 1
    stat["distinct weights of the colour and weak multiplets (type, weights): components"] = {str(k): v for k, v in sorted(dims.items())}
    ten = {}
    for t, z in raw["c3"].items():
        ten[tuple(sorted(t))] = complex(z)
    for t, v in raw["val"].items():
        ten[tuple(sorted(t))] = GST * complex(v[0]) / 2 / np.pi
    tw = [int(x) for x in amp.al.tw]
    with open(out, "wb") as h:
        pickle.dump({"key": L["key"], "vec": vec, "comps": comps, "ten": ten, "tw": tw, "q": q, "stat": stat}, h)
    print(json.dumps(stat, indent=1), f"{memory():.0f} MB", flush=True)


class Exact:
    def __init__(self, c, path, zeros=None, five=None):
        with open(path, "rb") as h:
            d = pickle.load(h)
        assert d["key"] == c.d["key"]
        self.c, self.vec, self.comps, self.ten, self.tw, self.stat = c, d["vec"], d["comps"], d["ten"], d["tw"], Counter()
        self.five = {}
        five = five or __import__("os").environ.get("REAL_W_FIVE")
        if five:  # degree 5: only values with error below 10 % (or compatible with zero) enter
            for r in json.load(open(five, encoding="utf8"))["rows"]:
                if r["mu"] is not None and (r["error"] < 0.1 * abs(r["mu"]) or abs(r["mu"]) + 3 * r["error"] < 0.05):
                    self.five[tuple(sorted(r["fields"]))] = GST**2 * (r["mu"] if abs(r["mu"]) + 3 * r["error"] >= 0.05 else 0.0)
        self.zero = set()
        if zeros:
            z = json.load(open(zeros, encoding="utf8"))
            self.zero = {tuple(sorted(c.name.index(a) for a in m)) for m in z["zero monomials"]}
        self.byids = defaultdict(list)
        for m in self.zero:
            self.byids[tuple(sorted(c.comp[j][0] for j in m))].append(m)

    def legs(self, f):
        """One vector over the fields of the amplitude for each field of f; None if the charges of no choice of components add up to zero."""
        c = self.c
        ch = [j for j in f if c.type[j] != "1"]
        if not ch:
            return [self.vec[j] for j in f]
        rest = -c.q[[j for j in f if c.type[j] == "1"]].sum(0) if len(ch) < len(f) else np.zeros(22, np.int64)
        for pick in itertools.product(*(self.comps[j] for j in ch)):
            if (np.sum([w for w, _ in pick], 0) == rest).all():
                it = iter(pick)
                return [next(it)[1] if c.type[j] != "1" else self.vec[j] for j in f]
        return None

    def value(self, f):
        f = list(f)
        if len(f) == 5 and self.five and all(self.c.type[j] == "1" for j in f):
            ks = [tuple(sorted(k)) for k in itertools.product(*(self.vec[j] for j in f))]
            if all(k in self.five for k in ks):
                tot = sum(self.five[k] * np.prod([self.vec[j][i] for j, i in zip(f, kk, strict=True)]) for k, kk in zip(ks, itertools.product(*(self.vec[j] for j in f)), strict=True))
                return complex(tot) / math.prod(math.factorial(n) for n in Counter(f).values())
            return None
        if len(f) not in (3, 4):
            return None
        lg = self.legs(f)
        if lg is None:
            self.stat["no neutral choice of components"] += 1
            return None
        tot = 0j
        for ks in itertools.product(*(v.items() for v in lg)):
            z = self.ten.get(tuple(sorted(k for k, _ in ks)))
            if z is not None:
                tot += z * np.prod([a for _, a in ks])
        return complex(tot) / math.prod(math.factorial(n) for n in Counter(f).values())

    def ids(self, f):
        """Fields of the amplitude of a monomial of the labels, if every field is one of them."""
        return tuple(sorted(next(iter(self.vec[j])) for j in f)) if all(len(self.vec[j]) == 1 for j in f) else None

    def expand(self, f):
        """Every monomial of fields of the amplitude inside a monomial of the labels (several when a field is a combination)."""
        return sorted({tuple(sorted(ks)) for ks in itertools.product(*(self.vec[j] for j in f))})


def realfull(p, xi, seed, ex, law="A"):
    """e62f_set_full.Full with the exact coefficients to degree 4 and the exact zeros above; the rest drawn with law A (normal plus or minus 0.5, the base) or
    B (modulus log-uniform between 1/3 and 3, random sign)."""
    import e62f_set_full

    Full = getattr(e62f_set_full, "_orig_Full", e62f_set_full.Full)

    class Real(Full):
        def coef(self, f):
            """The numbers of the draw are taken in the order of the base also for the products whose value is exact, so that with law A the drawn part is that of the base."""
            f = list(f)
            c = self.c
            ids = tuple(sorted(c.comp[j][0] for j in f))
            t = c.vector(f)
            if t is not None and ids not in self.r:
                if law == "A":
                    r = self.rng.normal(size=len(t)) + 0.5 * np.sign(self.rng.normal(size=len(t)))
                else:
                    r = np.exp(self.rng.uniform(-np.log(3), np.log(3), len(t))) * np.sign(self.rng.normal(size=len(t)))
                rows = [c.vector(list(m)) for m in ex.byids.get(ids, [])]
                rows = np.array([x for x in rows if x is not None])
                if len(rows):  # the invariants that contain a monomial found zero are taken out
                    _, sv, vt = np.linalg.svd(rows, full_matrices=True)
                    k = int((sv > 1e-9 * max(sv[0], 1e-300)).sum())
                    r = vt[k:].T @ (vt[k:] @ r)
                self.r[ids] = r
            z = ex.value(f)
            if z is not None:
                return z
            return 0.0 if t is None else float(self.r[ids] @ t)

    return Real(p, xi, seed)


def realmany(full, ex):
    import e62f_set_point
    import mpmath as mp

    Many = getattr(e62f_set_point, "_orig_Many", e62f_set_point.Many)

    class RealMany(Many):
        def coef(self, f):
            z = ex.value(list(f))
            if z is not None:
                return mp.mpc(z.real, z.imag) if abs(z) > 1e-13 else mp.mpf(0)
            return Many.coef(self, f)

    return RealMany(full)


def published(fields, rawp, pub):
    """Control 1: the values of E16B8B00F3E2 against the published ones; the published numbering is that of plane_exchange_all.build(a2cubed_wide.json, 41, 0, 1)."""
    import plane_exchange_all as pa

    guard()
    with open(fields, "rb") as h:
        d = pickle.load(h)
    with open(rawp, "rb") as h:
        raw = pickle.load(h)
    fl = pa.build("data/a2cubed_wide.json", 41, 0, 1)
    key = lambda n, ch, od, pr, ro, r: (tuple(n), tuple(int(x) for x in ch), tuple(int(x) for x in od), tuple(int(x) for x in pr), tuple(int(x) for x in ro), tuple(int(x) for x in r))  # noqa: E731
    pool = defaultdict(list)
    for i, f in enumerate(fl.f):
        pool[key(f.n, f.charge, f.odd, f.pr, f.ro, f.r)].append(i)
    num = [pool[key(*f[:6])].pop(0) for f in d["f"]]
    assert not any(pool.values()) and sorted(num) == list(range(len(num)))
    p = json.load(open(pub, encoding="utf8"))
    pl = {tuple(t): z for t, z in p["lambda"]}
    pc = {tuple(t): complex(a, b) for t, a, b in p["C3"]}
    lam = {tuple(sorted(num[i] for i in t)): complex(v[0]) / 2 / np.pi for t, v in raw["val"].items()}
    c3 = {tuple(sorted(num[i] for i in t)): complex(z) for t, z in raw["c3"].items()}
    four = lambda t: sum(fl.f[i].n[0] % 2 for i in t) == 4  # noqa: E731
    res = {"fields renumbered (not in place)": sum(i != k for k, i in enumerate(num)), "cubics: published, here, common": [len(pc), len(c3), len(set(pc) & set(c3))], "quartics: published, here, common": [len(pl), len(lam), len(set(pl) & set(lam))],
           "largest |difference| of the moduli, cubics": max(abs(abs(c3[t]) - abs(pc[t])) for t in pc), "largest |difference|, cubics": max(abs(c3[t] - pc[t]) for t in pc),
           "largest |difference|, quartics with 0 or 2 twist fields": max(abs(lam[t] - pl[t]) for t in pl if not four(t)), "largest |difference| of the moduli, quartics with 0 or 2 twist fields": max(abs(abs(lam[t]) - abs(pl[t])) for t in pl if not four(t)),
           "largest difference of the moduli, four twist fields": max(abs(abs(lam[t]) - abs(pl[t])) for t in pl if four(t)),
           "four twist fields, non-zero: same sign, opposite sign": [sum(1 for t in pl if four(t) and abs(pl[t]) > 1e-5 and abs(lam[t] - pl[t]) < 1e-4), sum(1 for t in pl if four(t) and abs(pl[t]) > 1e-5 and abs(lam[t] + pl[t]) < 1e-4)]}
    print(json.dumps(res, indent=1, default=float), flush=True)


class Late(Exception):
    pass


def _late():
    raise Late


def zeros(labels, terms, char, deg, mapp, fields, out, seconds):
    import threading

    import e16b_couplings_zeros as ez
    import real_w as rw
    import twist_phase as tp
    import twist_phase_zeros as tz
    from e62f_set_search import Problem

    guard()
    p = Problem(labels, terms, int(char), int(deg))
    c = p.c
    ex = Exact(c, mapp)
    amp, d, new, osc = rw.load(fields)
    cl, lev = ez.Closure(amp), tz.Levels(tp.Form(amp), cut=10.0, most=60)
    # control 4: the two rules on the exact quartics of the whole content
    stat4 = Counter()
    for t, z in ex.ten.items():
        if len(t) != 4:
            continue
        nt = sum(ex.tw[i] for i in t)
        try:
            r = cl.zero(t) if nt <= 2 else lev.zero(t)[0]
        except AssertionError:
            r = None
        stat4[nt, "rule fails" if r is None else "rule: zero" if r else "rule: not zero", "exact zero" if abs(z) < 1e-6 else "exact non-zero"] += 1
    print("rules against the exact quartics (twist fields, rule, exact):", sorted(stat4.items()), flush=True)
    false = sum(v for (nt, r, e), v in stat4.items() if r == "rule: zero" and e == "exact non-zero")
    t0, known, stat = time.time(), {}, Counter()
    rows = sorted((int(e.sum()), tuple(int(c.v[i]) for i in np.repeat(np.arange(p.n), e))) for e in p.ex.astype(int) if e.sum() >= 5)
    for dg, f in rows:
        ids = ex.ids(f)
        every = ex.expand(f)
        nt = sum(ex.tw[i] for i in every[0])
        if time.time() - t0 > float(seconds):
            known[f] = "not tried"
        elif nt > 4:
            known[f] = "six or more twist fields"
        elif len(every) > 81:
            known[f] = "too many component monomials"
        else:
            box = {}

            def work(every=every, nt=nt, box=box):
                try:
                    box["r"] = "zero" if all((cl.zero(m) if nt <= 2 else lev.zero(m)[0]) for m in every) else "not zero by the rule"
                except AssertionError:
                    box["r"] = "rule fails"
                except Exception as e:  # noqa: BLE001
                    box["r"] = "error " + type(e).__name__
            th = threading.Thread(target=work, daemon=True)
            th.start()
            th.join(60)
            known[f] = box.get("r", "over 60 s")
            if th.is_alive():  # the thread cannot be stopped: wait for it, the time is counted
                th.join(600)
        nt = str(nt) + ("" if ids is not None else ", combination field")
        stat[dg, nt, known[f]] += 1
    res = {"note": "W monomials of the character (names multiplet.component) found zero by the picture rule (0 or 2 twist fields) or by the level sums (4). Lower bound on the zeros.", "key": c.d["key"], "char": int(char), "degree": int(deg), "seconds": round(time.time() - t0),
           "control on the exact quartics (twist fields, rule, exact)": [[*k, v] for k, v in sorted(stat4.items())], "false zeros in the control": false,
           "counts (degree, twist fields, result)": [[*k, v] for k, v in sorted(stat.items(), key=str)], "zero monomials": [[c.name[j] for j in f] for f, r in known.items() if r == "zero"] if not false else []}
    with open(out, "w", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(res, separators=(",", ":")) + "\n")
    for k, v in sorted(stat.items(), key=str):
        print(*k, v, flush=True)
    print("seconds", res["seconds"], "zero monomials", len(res["zero monomials"]), "false zeros in the control", false, f"{memory():.0f} MB", flush=True)


def check(labels, terms, char, deg, mapp, zf=None):
    """Control 3 and the count of W."""
    import wide2_chosen as w
    from allorders_point import small
    from e62f_set_search import Problem

    guard()
    p = Problem(labels, terms, int(char), int(deg))
    c = p.c
    w.normalise(c)
    ex = Exact(c, mapp, zf)
    print(json.dumps(ex_stat := pickle.load(open(mapp, "rb"))["stat"], indent=1))
    del ex_stat
    # W: by product of multiplets, exact values against the span of the hidden invariants of the labels
    groups, count = defaultdict(list), Counter()
    for e in p.ex.astype(int):
        f = [int(c.v[i]) for i in np.repeat(np.arange(p.n), e)]
        dg = len(f)
        if dg <= 4:
            z = ex.value(f)
            groups["W", tuple(sorted(c.comp[j][0] for j in f))].append((f, z))
            count[dg, "exact, non-zero" if abs(z) > 1e-9 else "exact zero (allowed by the rules of the labels)"] += 1
        else:
            ids = ex.ids(f)
            nt = None if ids is None else sum(ex.tw[i] for i in ids)
            count[dg, "zero by rule" if tuple(sorted(f)) in ex.zero else f"drawn ({'combination field' if nt is None else str(nt) + ' twist fields'})"] += 1
    on = list(c.v)
    z = small(c, on)
    for k, fields in {**p.blocks, **p.yuk}.items():
        for i in np.ndindex(tuple(map(len, fields))):
            f = tuple(b[j] for b, j in zip(fields, i, strict=True))
            for n in range(4 - len(f) + 1):
                for y in z.terms(f, n):
                    g = [*f, *(on[q] for q in y)]
                    groups[k, tuple(sorted(c.comp[j][0] for j in g))].append((g, ex.value(g)))
    worst, bad, tot, none = defaultdict(float), Counter(), Counter(), Counter()
    for (k, _ids), lst in groups.items():
        kind = "W" if k == "W" else "masses" if len(p.blocks.get(k, p.yuk.get(k))) == 2 else "Yukawas"
        if any(v is None for _, v in lst):
            none[kind] += 1
            continue
        t = np.array([c.vector(f) * math.prod(math.factorial(n) for n in Counter(f).values()) / math.prod(math.factorial(n) for n in Counter(f).values()) for f, _ in lst], float)
        v = np.array([x for _, x in lst])
        r = v - t @ np.linalg.lstsq(t.astype(complex), v, rcond=1e-10)[0]
        rel = float(np.abs(r).max() / max(np.abs(v).max(), 1e-300)) if np.abs(v).max() > 1e-9 else 0.0
        worst[kind] = max(worst[kind], rel)
        tot[kind] += 1
        bad[kind] += rel > 1e-6
    print("control 3, products of multiplets: (kind, products, with residual above 1e-6, largest relative residual, without a neutral choice of components)")
    for kind in tot | none:
        print(" ", kind, tot[kind], bad[kind], f"{worst[kind]:.2e}", none[kind])
    print("W of the character by degree:")
    for k, v in sorted(count.items()):
        print(" ", *k, v)
    print("sizes of the exact effective coefficients of W: cubic", np.round(np.percentile([abs(x) for (k, _), lst in groups.items() if k == "W" for f, x in lst if len(f) == 3 and abs(x) > 1e-9] or [0], [0, 50, 100]), 4).tolist(),
          "quartic", np.round(np.percentile([abs(x) for (k, _), lst in groups.items() if k == "W" for f, x in lst if len(f) == 4 and abs(x) > 1e-9] or [0], [0, 50, 100]), 4).tolist(), f"{memory():.0f} MB", flush=True)


if __name__ == "__main__":
    signal.signal(signal.SIGINT, signal.SIG_DFL)
    {"build": build, "published": published, "zeros": zeros, "check": check}[sys.argv[1]](*sys.argv[2:])
