# ruff: noqa: E501
r"""Master integrals of the tree-level coefficients without twist fields (task exact-higher, section 2).

A coefficient of k fields is  mu = (2 pi)^-(k-3) sum_pieces w_p J(e_p):  w_p = (cocycle sign) (1/sqrt 2 per field moved by N) (1/sqrt 3 per field in picture 0),
e_p the exponents of the piece (inner products of the momenta, left and right), J(e) = int prod |z_i - z_j|^... the free-field integral. The momenta live in a lattice whose
inner products are thirds, so few different J occur: the masters. This script lists them, evaluates each once and writes every coefficient as a sum over them.
four  FIELDS.pkl NAME                the masters of the quartics without twist fields (exact arithmetic, Gamma functions)
two   FIELDS.pkl NAME                the masters of the quartics with two twist fields (cover integrals)
five  FIELDS.pkl NAME [LIST.json]    the masters of the five-field terms without twist fields (closed form, 30 digits); monomials from the fields file or from LIST.json
six   FIELDS.pkl LIST.json OUT.json SAMPLES [W | all]   the masters of the six-field terms without twist fields (Monte Carlo, SAMPLES points each, two seeds) and every such coefficient from them
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE four|five|six ...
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

LAM = mp.gamma(mp.mpf(1) / 3) ** 3 / (2 * mp.sqrt(3) * mp.gamma(mp.mpf(2) / 3) ** 3)


def load(path):
    import higher_couplings_amplitude as h

    d = pickle.load(open(path, "rb"))
    if "number" in d:
        import b565_descent_zeros as bz

        amp = bz.amplitude(path)[0]
        g = np.array(d["gram"]) / 432**2
        lev = [1 - 0.25 - float(np.array(f[1]) @ g @ np.array(f[1])) / 2 if f[0][0] % 2 else 0.0 for f in d["f"]]
        osc = {i for i, x in enumerate(lev) if x > 0.4}
        new = {i: k for k, i in enumerate(i for i in range(len(d["f"])) if i not in osc)}
        return amp, {n: [tuple(new[i] for i in t) for t in v if not osc & set(t)] for n, v in d["terms"].items()}
    return h.Amplitude(d), d["terms"]


def rational(x, den=5000):
    f = Fr(float(x)).limit_denominator(den)
    return str(f) if abs(float(f) - float(x)) < 1e-9 * max(1, abs(float(x))) else None


# ---------------------------------------------------------------- four fields
def four(path, name):
    import exact_higher_structure as st

    A, terms = load(path)
    al = A.al
    keys, weights, n = Counter(), Counter(), 0
    for ids in terms[4]:
        if any(al.tw[i] for i in ids):
            continue
        n += 1
        acc = defaultdict(complex)
        for u in itertools.product(A.terms(ids[0], -0.5, 1, True), A.terms(ids[1], -0.5, -1, True), A.terms(ids[2], 0, 0, True), A.terms(ids[3], -1, 0, True)):
            if np.abs(sum(z[1] for z in u) - A.K0).max() > 1e-6:
                continue
            k = [z[0] for z in u]
            ph = al.eps(k[0], k[1]) + al.eps(k[0] + k[1], k[2]) + al.eps(k[0] + k[1] + k[2], k[3])
            acc[(*A.pair(u[2][1], u[3][1]), *A.pair(u[1][1], u[2][1]))] += complex(u[0][2] * u[1][2] * u[2][2] * u[3][2]) * (-1) ** ph
        moved = sum(A.moved(i) for i in ids)
        for key, w in acc.items():
            if abs(w) > 1e-12:
                keys[" ".join(map(str, key)), str(st.piece(*key))] += 1
        tot = sum(acc.values())                                # every piece has the same master: lambda / Lambda = sqrt(3) * sum of the weights
        weights[moved, rational(abs(tot) * 3**0.5 * 2 ** (moved / 2))] += 1
    res = {"content": name, "quartics without twist fields": n, "masters (exponents a, abar, b, bbar; Gamma(1/3)^e1 Gamma(2/3)^e2 times rational): pieces": [[*k, v] for k, v in sorted(keys.items())],
           "(fields moved by N, |sum of signs of the closing combinations|): monomials": [[*k, v] for k, v in sorted(weights.items(), key=str)]}
    print(json.dumps(res, indent=1), flush=True)
    return res


# ---------------------------------------------------------------- five fields
def five(path, name, lst=None):
    import higher_couplings_five as hf

    mp.mp.dps = 30
    A, terms = load(path)
    al = A.al
    todo = [tuple(m["ids"]) for m in json.load(open(lst))["monomials"] if len(m["fields"]) == 5 and m["twist"] == 0] if lst else [q for q in terms[5] if not any(al.tw[i] for i in q)]
    f = hf.Five(A)
    masters, per, worst, kinds = {}, [], 0.0, Counter()
    for ids in todo:
        lists = [A.terms(ids[0], -0.5, 1, True), A.terms(ids[1], -0.5, -1, True)] + [A.terms(i, p, 0, True) for i, p in zip(ids[2:], (0, 0, -1), strict=True)]
        acc = defaultdict(complex)
        for z in itertools.product(*lists):
            if np.abs(sum(y[1] for y in z) - A.K0).max() > 1e-6:
                continue
            n, ph, w = z[0][0].copy(), 0, z[0][2]
            for y in z[1:]:
                ph += al.eps(n, y[0])
                n, w = n + y[0], w * y[2]
            p = [y[1] for y in z]
            acc[(A.pair(p[3], p[4]), A.pair(p[1], p[3]), A.pair(p[2], p[4]), A.pair(p[1], p[2]), A.pair(p[2], p[3]))] += complex(w) * (-1) ** ph
        closing = len(acc)
        acc = {k: w for k, w in acc.items() if abs(w) > 1e-12}
        tot = mp.mpc(0)
        for k, w in acc.items():
            if k not in masters:
                masters[k] = (f.int(k, 1e-6) + f.int(k, -1e-6)) / 2 / (2 * mp.pi) ** 2 / LAM**2
            tot += w * masters[k]
        moved = sum(A.moved(i) for i in ids)
        per.append((len(acc), moved, complex(tot)))
        if abs(tot) < 1e-9:
            kinds["no combination closes" if not closing else "the signs cancel master by master" if not acc else "different masters cancel"] += 1
        worst = max(worst, abs(complex(tot).imag))
    res = {"content": name, "five-field monomials without twist fields": len(todo), "pieces per monomial (count)": sorted(Counter(p[0] for p in per).items()), "different masters": len(masters),
           "masters: J / ((2 pi)^2 Lambda^2), and 3 J / ... as a fraction when it is one": sorted({(round(float(v.real), 10), rational(3 * v.real)) for v in masters.values()}, key=str),
           "largest imaginary part of a coefficient": worst, "zeros by mechanism": dict(kinds),
           "|mu| / Lambda^2 times 2^(moved / 2) as a fraction (count)": sorted(Counter(rational(abs(t) * 2 ** (m / 2)) for _, m, t in per).items(), key=str)}
    print(json.dumps(res, indent=1), flush=True)
    return res


def two(path, name):
    """Quartics with two twist fields: the masters (cover integrals) and their values over Lambda."""
    A, terms = load(path)
    al = A.al
    s = mp.mpf("1e-10") * 7 / 10
    masters, per = {}, Counter()
    for ids in terms[4]:
        tw = [i for i in ids if al.tw[i]]
        ev = [i for i in ids if not al.tw[i]]
        if len(tw) != 2:
            continue
        (a, b), (x, y) = tw, ev
        ket, _ = A.tket(b, -1)
        end = A.K0 - A.tket(a, 1)[0]
        n = 0
        for (_, v1, _), (_, v2, _) in itertools.product(A.terms(x, -1, 0, False), A.terms(y, 0, 0, False)):
            g1, g2 = al.e(v1), al.e(v2)
            if np.abs(ket + g1 + g2 - end).max() > 1e-6:
                continue
            o2 = v2 - g2
            key = (*(z + 1 for z in A.pair(2 * g2, ket, o2, o2)), *A.pair(v1, v2), *A.pair(v1, v2 @ al.N))
            if key not in masters:
                masters[key] = complex(A.i2(key, s, s) / (2 * mp.pi) / LAM)
            n += 1
        per[n] += 1
    out = []
    for key, v in sorted(masters.items(), key=str):
        x = 6 * np.log2(abs(v)) if abs(v) > 1e-9 else None
        fit = None
        if x is not None:
            for j in (0, 1, -1, 2, -2):
                y = x - 6 * j * np.log2(3)
                if abs(y - round(y)) < 1e-6:
                    fit = [int(round(y)), j]
                    break
        out.append([" ".join(map(str, key)), round(v.real, 9), round(v.imag, 9), fit])
    res = {"content": name, "pieces per monomial (count)": sorted(per.items()), "masters": len(masters), "masters that are 2^(n/6) 3^j (times a sign)": sum(z[3] is not None for z in out),
           "masters that vanish": sum(abs(complex(z[1], z[2])) < 1e-9 for z in out), "masters: exponents, J / (2 pi Lambda), [n, j]": out}
    print(json.dumps(res, indent=1), flush=True)
    return res


# ---------------------------------------------------------------- six fields
def canonical(key, n):
    """Exponent key of mc.pieces (no twist fields) up to the relabelling of the n integrated points.

    WARNING (R7978): the sign (-1)^(a - b) of a pair that changes direction is lost here; 18 tensor zeros of B565D9970A05 rest on it.
    """
    best = None
    for perm in itertools.permutations(range(1, n + 1)):
        lab = {0: 0, n + 1: n + 1, **{i + 1: p for i, p in enumerate(perm)}}
        k = tuple(sorted(((*sorted((lab[i], lab[j])), "-"), a, b) for (i, j, _), a, b in key))
        if best is None or k < best:
            best = k
    return best


def integrate(key, n, samples, seed, blocks=20):
    import higher_couplings_mc as mc

    s = mc.Sampler(n, (0, 1), False, np.random.default_rng(seed))
    vals = []
    for _ in range(blocks):
        z, d = s.draw(samples // blocks)
        one = np.ones(len(d), complex)
        p = [one, *z, 0 * one]
        x = np.ones(len(d), complex)
        for nm, a, b in key:
            x = x * mc.power(p[nm[0]] - p[nm[1]], a, b)
        x = np.where(np.isfinite(x), x, 0)
        vals.append((x / d).mean())
    v = np.array(vals) / (2 * np.pi) ** n
    return v.mean(), abs(v.std() / np.sqrt(blocks - 1))


def six(path, lst, out, samples, which="W"):
    import higher_couplings_mc as mc

    A, _ = load(path)
    t0 = time.time()
    todo = [m for m in json.load(open(lst))["monomials"] if len(m["fields"]) == 6 and m["twist"] == 0 and (which == "all" or "W" in m["in"])]
    rows, masters = [], {}
    for m in todo:
        q = tuple(m["ids"])
        o, mg = mc.best(A, q, seed=0)
        if mg is None:
            rows.append({**m, "pieces": [], "margin": None})
            continue
        acc, _ = mc.pieces(A, o)
        pcs = defaultdict(complex)
        for k, w in acc.items():
            if abs(w) > 1e-12:
                pcs[canonical(k, 3)] += w
        pcs = {k: w for k, w in pcs.items() if abs(w) > 1e-12}
        for k in pcs:
            masters.setdefault(k, len(masters))
        rows.append({**m, "pieces": [[masters[k], w.real, w.imag] for k, w in pcs.items()], "margin": float(mg), "moved": int(sum(A.moved(i) for i in q))})
    print("monomials", len(rows), "different masters", len(masters), "pieces per monomial", sorted(Counter(len(r["pieces"]) for r in rows).items()), f"{time.time() - t0:.0f} s", flush=True)
    if int(samples) == 0:                                      # only the count
        print("monomials by masters used", sorted(Counter(tuple(sorted(p[0] for p in r["pieces"])) for r in rows).items()), flush=True)
        return
    val = {}
    lam3 = float(LAM) ** 3
    for k, i in masters.items():
        r = [integrate(k, 3, int(samples), seed) for seed in (11, 12)]
        v = (r[0][0] + r[1][0]) / 2
        e = max(r[0][1], r[1][1], abs(r[0][0] - r[1][0]) / 2) / 2**0.5
        val[i] = (complex(v), float(e))
        print("master", i, "J / (2 pi)^3 =", np.round(v, 5), "+-", round(e, 5), "| / Lambda^3:", np.round(v.real / lam3, 5), "| 3 sqrt(3) J / Lambda^3:", np.round(27**0.5 * v.real / lam3, 4), f"{time.time() - t0:.0f} s", flush=True)
    for r in rows:
        r["mu"] = float(sum((a + 1j * b) * val[i][0] for i, a, b in r["pieces"]).real)
        r["imaginary"] = float(sum((a + 1j * b) * val[i][0] for i, a, b in r["pieces"]).imag)
        r["error"] = float(sum(abs(a + 1j * b) * val[i][1] for i, a, b in r["pieces"]))
        r.pop("ids", None)
    json.dump({"note": "Six-field coefficients without twist fields from master integrals: mu = sum over pieces [master, Re w, Im w] of w J / (2 pi)^3. masters: exponents ((point, point, '-'), left, right) with points 0 = the field at 1, 1 to 3 integrated, 4 = the field at 0.",
               "samples per master and seed": int(samples), "masters": [{"index": i, "exponents": [[list(map(int, nm[:2])), a, b] for nm, a, b in k], "J / (2 pi)^3": [val[i][0].real, val[i][0].imag], "error": val[i][1]} for k, i in masters.items()], "rows": rows},
              open(out, "w"), separators=(",", ":"))
    print("done", f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    {"four": four, "five": five, "six": six, "two": two}[sys.argv[1]](*sys.argv[2:])
