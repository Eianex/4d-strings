# ruff: noqa: E501
r"""Structure of the tree-level coefficients of the a2cubed class at the rational point (task exact-higher, section 2).

grid     every exact value we have against  sign Lambda^(k-3) 2^(n/6) 3^j  (n integer, j in {0, 1, -1, 2}); writes OUT.json
rational FIELDS.pkl NAME   quartics without twist fields in exact arithmetic: every piece is pi Gamma(1/3)^3 / Gamma(2/3)^3 times a rational, so
         lambda / Lambda = sqrt(3) sum_pieces weight * rational; compared with the Gamma-function value of Amplitude.quartic
formula  FIELDS.pkl QUARTICS.json NAME   n of the non-zero quartics against lattice data (twist fields, fields moved by N, odd norms), fitted on the monomials of even index and tested on the odd ones
rule     FIELDS.pkl FIVE.json   the picture rule of zeros (e16b_couplings_zeros.Closure) against exact five-field values without twist fields
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE grid OUT.json | rational ... | formula ... | rule ...
"""

import itertools
import json
import pickle
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import mpmath as mp
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
LAM = float(mp.gamma(mp.mpf(1) / 3) ** 3 / (2 * mp.sqrt(3) * mp.gamma(mp.mpf(2) / 3) ** 3))


def fit(v, k):
    """(n, j, distance of n from an integer) of the best  Lambda^(k-3) 2^(n/6) 3^j."""
    best = None
    for j in (0, 1, -1, 2):
        x = 6 * np.log2(abs(v) / LAM ** (k - 3) / 3.0**j)
        d = abs(x - round(x))
        if best is None or d < best[2] - 1e-12:
            best = (int(round(x)), j, float(d))
    return best


def grid(out, *extra):
    sets = {}
    q = json.loads((DATA / "e16b_couplings.json").read_text())
    sets["quartics E16B8B00F3E2 (0 or 2 twist fields; 7 digits)"] = (4, [z for _, z in q["lambda"]], 2e-6)
    q = json.loads((DATA / "b565_top_rule_quartic.json").read_text())
    sets["quartics B565D9970A05 (8 digits)"] = (4, [z for _, z in q["lambda"]], 2e-7)
    for nm in ("e16b", "28", "2"):
        q = json.loads((DATA / f"twist_phase_{nm}.json").read_text())
        sets[f"quartics with four twist fields, {nm} (5 to 7 digits)"] = (4, [z for _, z in q["lambda"]], 2e-4)
    q = json.loads((DATA / "higher_couplings_28_five.json").read_text())
    sets["five fields without twist fields, content 28 (7 digits)"] = (5, [z for _, z in q["exact, no twist fields"]], 2e-6)
    sets["five fields with two twist fields, content 28 (Monte Carlo, not a test)"] = (5, [z for _, z, e in q["two twist fields"] if e and abs(z) > 20 * e], None)
    q = json.loads((DATA / "twist_phase_five.json").read_text())
    for f in extra:
        q = json.loads(Path(f).read_text())
        rows = [r for r in q["rows"] if r.get("mu") is not None]
        if any("spread" in r for r in rows):
            sets[f"five fields without twist fields, B565D9970A05 class 18 ({Path(f).name})"] = (5, [r["mu"] for r in rows if "spread" in r], 2e-6)
        mcs = [r for r in rows if "error" in r and r.get("runs") and abs(r["mu"]) > 20 * r["error"]]
        if mcs:
            k = len(mcs[0]["fields"])
            sets[f"{k} fields, Monte Carlo with error below 5 % ({Path(f).name}; statistical test only)"] = (k, [(r["mu"], r["error"]) for r in mcs], None)
    res = {}
    for name, (k, vals, tol) in sets.items():
        mc = tol is None
        pairs = [(v if not mc or not isinstance(v, tuple) else v[0], None if not isinstance(v, tuple) else v[1]) for v in vals]
        non = [(v, e) for v, e in pairs if abs(v) > 1e-5]
        row = {"degree": k, "values": len(pairs), "zero": len(pairs) - len(non)}
        fits = [fit(v, k) for v, _ in non]
        if not mc:
            tn = [6 * tol / abs(v) / np.log(2) + 1e-9 for v, _ in non]       # tolerance on n from the digits stored
            ok = [f[2] < t for f, t in zip(fits, tn, strict=True)]
            row |= {"on the grid": int(sum(ok)), "off the grid": int(len(ok) - sum(ok)), "by power of 3 (j: count)": dict(Counter(str(f[1]) for f, o in zip(fits, ok, strict=True) if o)),
                    "n (count)": sorted(Counter(f[0] for f, o in zip(fits, ok, strict=True) if o and f[1] == 0).items()), "largest distance of n from an integer, on the grid": max((f[2] for f, o in zip(fits, ok, strict=True) if o), default=None),
                    "off the grid: values": sorted({round(abs(v), 6) for (v, _), o in zip(non, ok, strict=True) if not o})[:12]}
        else:
            # Monte Carlo: distance to the nearest grid point of 2^(n/6) alone and of 2^(n/6) 3^j, in units of the error
            d1, d2 = [], []
            for v, e in non:
                x = 6 * np.log2(abs(v) / LAM ** (k - 3))
                s = 6 * (e or 0.01 * abs(v)) / abs(v) / np.log(2)
                d1.append(abs(x - round(x)) / s)
                d2.append(fit(v, k)[2] / s)
            row |= {"non-zero": len(non), "within 2 sigma of 2^(n/6)": int(sum(x < 2 for x in d1)), "within 2 sigma of 2^(n/6) 3^j": int(sum(x < 2 for x in d2)),
                    "median error in units of n": float(np.median([6 * (e or 0.01 * abs(v)) / abs(v) / np.log(2) for v, e in non])) if non else None}
        res[name] = row
        print(name, json.dumps(row), flush=True)
    json.dump({"note": "Exact values against sign Lambda^(k-3) 2^(n/6) 3^j. Lambda = Gamma(1/3)^3 / (2 sqrt(3) Gamma(2/3)^3).", "Lambda": LAM, "sets": res}, open(out, "w"), indent=1)


# ---------------------------------------------------------------- quartics without twist fields in exact arithmetic
def gamma_class(x):
    """Gamma(x) = Gamma(r) * rational for x = r + integer, r in {1/3, 2/3}; (r, rational). None if x is an integer or not a third."""
    x = Fr(x)
    r = x % 1
    if r not in (Fr(1, 3), Fr(2, 3)):
        return None
    p, y = Fr(1), r
    while y < x:
        p, y = p * y, y + 1
    while y > x:
        y -= 1
        p /= y
    return r, p


def piece(a, ab, b, bb):
    """sphere(a, b, ab, bb) = pi Gamma(1/3)^e1 Gamma(2/3)^e2 * rational: (e1, e2, rational) or None."""
    num = [1 + a, 1 + b, -1 - ab - bb]
    den = [-ab, -bb, a + b + 2]
    e, rho = {Fr(1, 3): 0, Fr(2, 3): 0}, Fr(1)
    for x, s in [(y, 1) for y in num] + [(y, -1) for y in den]:
        g = gamma_class(x)
        if g is None:
            return None
        e[g[0]] += s
        rho *= g[1] ** s
    return e[Fr(1, 3)], e[Fr(2, 3)], rho


def rational(path, name):
    import higher_couplings_amplitude as h

    d = pickle.load(open(path, "rb"))
    if "number" in d:
        import b565_descent_zeros as bz

        A = bz.amplitude(path)[0]
        terms = [t for t in pickle.load(open(path, "rb"))["terms"][4]]
        d2 = pickle.load(open(path, "rb"))
        lev = [1 - 0.25 - float(np.array(f[1]) @ (np.array(d2["gram"]) / 432**2) @ np.array(f[1])) / 2 if f[0][0] % 2 else 0.0 for f in d2["f"]]
        osc = {i for i, x in enumerate(lev) if x > 0.4}
        new = {i: k for k, i in enumerate(i for i in range(len(d2["f"])) if i not in osc)}
        terms = [tuple(new[i] for i in t) for t in terms if not osc & set(t)]
    else:
        A, terms = h.Amplitude(d), d["terms"][4]
    al = A.al
    s = mp.mpf("1e-10") * 7 / 10
    classes, worst, squares, n, bad = Counter(), 0.0, Counter(), 0, 0
    for ids in terms:
        if any(al.tw[i] for i in ids):
            continue
        n += 1
        acc = {}
        for u in itertools.product(A.terms(ids[0], -0.5, 1, True), A.terms(ids[1], -0.5, -1, True), A.terms(ids[2], 0, 0, True), A.terms(ids[3], -1, 0, True)):
            if np.abs(sum(z[1] for z in u) - A.K0).max() > 1e-6:
                continue
            k = [z[0] for z in u]
            ph = al.eps(k[0], k[1]) + al.eps(k[0] + k[1], k[2]) + al.eps(k[0] + k[1] + k[2], k[3])
            key = (*A.pair(u[2][1], u[3][1]), *A.pair(u[1][1], u[2][1]))
            acc[key] = acc.get(key, 0) + u[0][2] * u[1][2] * u[2][2] * u[3][2] * (-1) ** ph
        tot, ok = mp.mpc(0), True
        for key, w in acc.items():
            if abs(w) < 1e-20:
                continue
            p = piece(*key)
            classes["integer or other exponent" if p is None else f"Gamma(1/3)^{p[0]} Gamma(2/3)^{p[1]}"] += 1
            if p is None or p[:2] != (3, -3):
                ok = False
                continue
            tot += w * mp.sqrt(3) * mp.mpf(p[2].numerator) / p[2].denominator
        num = complex(A.quartic(ids, s, s)[0] / (2 * mp.pi)) / LAM
        if not ok:
            bad += 1
            continue
        worst = max(worst, abs(complex(tot) - num))
        sq = Fr(float(abs(tot)) ** 2).limit_denominator(10000)
        assert abs(float(sq) - float(abs(tot)) ** 2) < 1e-12
        squares[str(sq)] += 1
    res = {"content": name, "quartics without twist fields": n, "pieces by class": dict(classes), "monomials with a piece of another class (not covered)": bad,
           "largest |exact arithmetic - Gamma functions| of lambda / Lambda": worst, "(lambda / Lambda)^2 as a fraction: count": dict(squares)}
    print(json.dumps(res, indent=1), flush=True)
    return res


# ---------------------------------------------------------------- n from lattice data
def formula(path, quartics, name):
    import higher_couplings_amplitude as h

    d = pickle.load(open(path, "rb"))
    if "number" in d:
        import b565_descent_zeros as bz

        A, at, _ = bz.amplitude(path)
    else:
        A, at = h.Amplitude(d), None
    al = A.al
    rows = []
    for t, z in json.loads(Path(quartics).read_text())["lambda"]:
        if abs(z) < 1e-6 or (at is not None and any(i not in at for i in t)):
            continue
        ids = [at[i] for i in t] if at is not None else t
        nt = sum(al.tw[i] for i in ids)
        mv = sum(A.moved(i) for i in ids if not al.tw[i])
        o2 = sum(al.ip(al.fields[i][3], al.fields[i][3], mt) for i in ids for mt in (al.metl, al.metr))
        n, j, dist = fit(z, 4)
        if j == 0 and dist < 1e-3:
            rows.append((nt, mv, round(6 * o2, 6), n))
    rows = np.array(rows, float)
    res = {"content": name, "non-zero quartics used": len(rows)}
    for nt in (0, 2, 4):
        r = rows[rows[:, 0] == nt]
        if len(r) < 6:
            continue
        x = np.c_[np.ones(len(r)), r[:, 1], r[:, 2]]
        tr, te = slice(0, None, 2), slice(1, None, 2)
        c = np.linalg.lstsq(x[tr], r[tr, 3], rcond=None)[0]
        pred = np.round(x[te] @ c)
        res[f"{nt} twist fields"] = {"monomials": len(r), "n (count)": sorted(Counter(r[:, 3].astype(int).tolist()).items()), "fit n = c0 + c1 moved + c2 (6 odd norm), on even indices": np.round(c, 4).tolist(),
                                     "test on odd indices: right, wrong": [int((pred == r[te, 3]).sum()), int((pred != r[te, 3]).sum())],
                                     "n mod 3 (count)": sorted(Counter((r[:, 3].astype(int) % 3).tolist()).items()),
                                     "distinct (moved, 6 odd norm) -> distinct n": {f"{int(a)},{b:g}": sorted(set(r[(r[:, 1] == a) & (r[:, 2] == b), 3].astype(int).tolist())) for a, b in sorted(set(map(tuple, r[:, 1:3].tolist())))}}
    print(json.dumps(res, indent=1), flush=True)
    return res


def rule(path, five):
    import e16b_couplings_zeros as ez
    import higher_couplings_amplitude as h

    A = h.Amplitude(pickle.load(open(path, "rb")))
    cl, stat = ez.Closure(A), Counter()
    for t, z in json.loads(Path(five).read_text())["exact, no twist fields"]:
        stat["rule: zero" if cl.zero(tuple(sorted(t))) else "rule: not zero", "exact zero" if abs(z) < 1e-6 else "exact non-zero"] += 1
    res = {"picture rule against the exact five-field values without twist fields": [[*k, v] for k, v in sorted(stat.items())]}
    print(json.dumps(res), flush=True)
    return res


if __name__ == "__main__":
    {"grid": grid, "rational": rational, "formula": formula, "rule": rule}[sys.argv[1]](*sys.argv[2:])
