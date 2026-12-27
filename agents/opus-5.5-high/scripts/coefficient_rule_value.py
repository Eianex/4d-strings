# ruff: noqa: E501
r"""Values from the coefficient rule (task coefficient-rule, section 2): coefficient = V sum_t w_t lambda(L_t) lambda(R_t), everything exact.

lambda: rational number read from its residues modulo several primes p = 1 mod 6. V = int |H|^2, H the right-moving form: from one member of the same family
(same exponents modulo 1) that integrates point by point (coefficient_rule.exact), divided by its own lambda. No integral is evaluated numerically.
Run: python FILE FIELDS.pkl VALUES.json KEY OUT.json NAME [MAX]   |   python FILE table FIELDS.pkl SCAN.json OUT.json [DEGREE]
"""

import itertools
import json
import math
import sys
import time
from collections import Counter
from fractions import Fraction as Fr

import coefficient_rule as cr
import coefficient_rule_zero as cz
import numpy as np

PRIMES = (7, 13, 19, 31, 37, 43)
MORE = (61, 67)                                                # asked only when the first primes do not settle the rational
CHANCE = 1e-6                                                  # largest accepted probability that random residues give so small a rational


def crt(res):
    x, m = 0, 1
    for r, p in res:
        x += m * ((r - x) * pow(m, -1, p) % p)
        m *= p
    return x % m, m


def ratio(res):
    """Smallest rational with the given residues, and whether it is certain (see chance)."""
    m, x = math.prod(p for _, p in res), crt(res)[0]
    a, b, u, v = m, x, 0, 1
    while b * b * 2 > m:
        q = a // b
        a, b, u, v = b, a - q * b, v, u - q * v
    if not v or math.gcd(b, v) > 1 or any(v % p == 0 for _, p in res):
        return None, False
    f = Fr(b if v > 0 else -b, abs(v))
    return f, chance(f, res) < CHANCE


def chance(f, res):
    """Probability that random residues modulo these primes belong to some rational with |numerator x denominator| no larger than that of F: about 2 h (1 + log h) such rationals, over the product of
    the primes.  Until 27 Dec 2026 the test was only "the last prime agrees with the others": with five primes every residue is some a / b with a, b < 1000, so a number that is not rational passed
    once in 43 tries (695/179 in 3D9BBDB6B447, task degree6-audit)."""
    h = max(abs(f.numerator) * f.denominator, 1)
    return 2 * h * (1 + math.log(h)) / math.prod(p for _, p in res)


class Value(cz.Rule):
    def comps(self, p, polys):
        """Components of K P along the eigenspace of the reference right form (dimension 1 needed): list of residues, or None."""
        self.array(p)
        memo = {}

        def K(P):
            out = {}
            for k, v in P.items():
                if k not in memo:
                    memo[k] = self.cartier({k: 1})
                for j, w in memo[k].items():
                    out[j] = (out.get(j, 0) + v * w) % p
            return {j: v for j, v in out.items() if v}

        im = [K(P) for P in polys]
        piv, basis, todo = {}, [], [v for v in im if v]

        def red(v):
            v, co = dict(v), {}
            while v:
                k = max(v)
                if k not in piv:
                    return v, co
                b, inv = piv[k]
                w = v[k] * inv % p
                co[b] = (co.get(b, 0) + w) % p
                for m, x in basis[b].items():
                    y = (v.get(m, 0) - w * x) % p
                    if y:
                        v[m] = y
                    else:
                        v.pop(m, None)
            return v, co

        while todo:
            r, _ = red(todo.pop())
            if r:
                k = max(r)
                piv[k] = (len(basis), pow(r[k], -1, p))
                basis.append(r)
                todo.append(K(r))
        d = len(basis)

        def vec(v):
            c = red(v)[1]
            return np.array([c.get(i, 0) for i in range(d)], np.int64)

        A = np.array([vec(K(b)) for b in basis], np.int64).T if d else np.zeros((0, 0), np.int64)
        ref = vec(im[0])
        for u in range(1, p):
            M = (A - u * np.eye(d, dtype=np.int64)) % p
            for _ in range(d.bit_length()):
                M = M @ M % p
            left = cz.nullspace(M.T % p, p)
            if len(left) and (left @ ref % p).any():
                if len(left) > 1:
                    return None
                c = [int((left @ vec(v) % p)[0]) for v in im]
                i = pow(c[0], -1, p)
                return [x * i % p for x in c]
        return None


def right_sum(r):
    """The right form belonging to the first left form: {exponents: rational}, with weights relative to the first term."""
    key, out = r.poly[0][0], {}
    for (pl, pr), w in zip(r.poly, r.w, strict=True):
        if pl == key:
            for k, v in pr.items():
                out[k] = out.get(k, 0) + v * w
    return {k: v for k, v in out.items() if v}


def modp(P, p):
    return {k: Fr(v).numerator * pow(Fr(v).denominator, -1, p) % p for k, v in P.items()}


def settle(r, polys, cs, residue):
    """(rational, certain?) from residue(components, p) at the primes of cs; if the rational is small but not certain, the primes MORE are asked."""
    res = [(residue(c, p), p) for p, c in cs]
    f, good = ratio(res)
    if f is not None and not good and chance(f, res) < 0.05:
        try:
            for p in MORE:
                c = r.comps(p, [modp(P, p) for P in polys])
                if c is None:
                    return res, False
                res.append((residue(c, p), p))
        except MemoryError:
            return res, False
        f, good = ratio(res)
    return (f, True) if good else (res, False)


def solve(terms, n, volumes, primes=PRIMES):
    """(value / (2 pi)^n Lambda^n as float, sum w lambda lambda, V) or a string."""
    r = Value(terms, n)
    H = right_sum(r)
    if not H:
        return "right form"
    polys = [H]
    for a, b in r.poly:
        polys += [a, b]
    try:
        cs = [(p, r.comps(p, [modp(P, p) for P in polys])) for p in primes]
    except MemoryError:
        return "too large"
    if any(c is None for _, c in cs):
        return "eigenspace of dimension > 1"

    def residue(c, p):
        return sum(w.numerator * pow(w.denominator, -1, p) * c[1 + 2 * i] * c[2 + 2 * i] for i, w in enumerate(r.w)) % p

    T, good = settle(r, polys, cs, residue)
    if not good:
        return ("lambda not rational", T)
    if T == 0:
        return 0.0, T, None
    # the volume: one solvable member of the family
    base = tuple(sorted(((k, v) for k, v in r.c.items()), key=str))
    rf = [(w, t[2]) for t, w, (pl, _) in zip(terms, r.w, r.poly, strict=True) if pl == r.poly[0][0]]
    fam = (base, tuple(sorted(((str(w), tuple(sorted(e.items(), key=str))) for w, e in rf), key=str)))
    if fam not in volumes:
        volumes[fam] = volume(r, n, rf, H, primes)
    V = volumes[fam]
    if V is None:
        return ("volume not found", T)
    return float(T) * V[0] * float(terms[0][0].real), T, V


def volume(r, n, rf, H, primes, most=3):
    """(V / ((2 pi)^n Lambda^n), description) from the first solvable member."""
    cover = any(k[1] == cr.O for k in r.c) or any(len(k) == 3 for k in r.c)
    pairs = sorted(set(r.c) | ({(i, cr.O) for i in range(1, n + 1)} if cover else set(itertools.combinations(range(n + 2), 2)) - {(0, n + 1)}), key=str)
    memo = {}
    for m in range(most + 1):
        for extra in itertools.combinations_with_replacement(pairs, m):
            e = dict(r.c)
            for k in extra:
                e[k] = e.get(k, Fr(0)) + 1
            tot = 0.0
            for w, right in rf:
                ex = {k: (e.get(k, Fr(0)), right.get(k, Fr(0))) for k in set(e) | set(right)}
                ex = {k: v for k, v in ex.items() if any(v)}
                try:
                    x = cr.exact_cover(ex, tuple(range(1, n + 1)), memo) if cover else cr.exact(ex, tuple(range(n + 2)), tuple(range(1, n + 1)), memo)
                except AssertionError:
                    x = None
                if x is None:
                    tot = None
                    break
                tot += float(w) * cr.number(x)
            if tot is None or abs(tot) < 1e-12:
                continue
            P = cz.expand({k: int(e.get(k, Fr(0)) - r.c.get(k, Fr(0))) for k in e}, n)
            cs = [(p, r.comps(p, [modp(H, p), modp(P, p)])) for p in primes]
            if any(c is None for _, c in cs):
                return None
            lam, good = settle(r, [H, P], cs, lambda c, p: c[1])
            if not good or lam == 0:
                continue
            return tot / float(lam) / (2 * math.pi) ** n / float(cr.lam()) ** n, [str(k) for k in extra], str(lam)
    return None


def table(fields, rows, out, top=7):
    """Closed values of the monomials of a file of coefficient_rule_scan.py that are not zero: |coefficient| / Lambda^(k-3) = V x (sum w lambda lambda)."""
    import b565_descent_zeros as bz

    amp, at, _ = bz.amplitude(fields)
    vol, stat, res, t0 = {}, Counter(), [], time.time()
    for r in json.load(open(rows))["rows"]:
        if r["degree"] > int(top) or r["degree"] < 5 or r["verdict"].startswith("zero") or (r["degree"] > 6 and not r["twist"]):
            continue
        ids = [at[i] for i in r["fields"]]
        tw = [i for i in ids if amp.al.tw[i]]
        got = []
        for o in cr.orders(amp, [*tw, *(i for i in ids if not amp.al.tw[i])]):
            f, n = cz.forms(amp, o)
            got.append(solve(f, n, vol, PRIMES if n < 3 else PRIMES[:5] if n < 4 else PRIMES[:3]) if f else (0.0, Fr(0), None))
            if not isinstance(got[-1], str) and isinstance(got[-1][0], float):
                break
        x = next((g for g in got if not isinstance(g, str) and isinstance(g[0], float)), None)
        kind = "closed value" if x else next((g if isinstance(g, str) else g[0] for g in got if g[0] == "volume not found"), got[0] if isinstance(got[0], str) else got[0][0])
        stat[r["degree"], r["twist"], kind] += 1
        row = {"names": r["names"], "degree": r["degree"], "twist": r["twist"], "result": kind}
        if x:
            row |= {"value / Lambda^(k-3)": abs(x[0]), "2^(n/6) 3^j": (cr.identify(abs(x[0])) or [None] * 3)[1:], "rational factor": str(x[1])}
        elif kind == "volume not found":
            row["rational factor"] = str(next(g[1] for g in got if g[0] == kind))
        res.append(row)
        if n > 3:
            print(row, f"{time.time() - t0:.0f} s", flush=True)
    json.dump({"counts": [[*k, v] for k, v in sorted(stat.items())], "rows": res}, open(out, "w"), indent=0)
    print(*(f"{k}: {v}" for k, v in sorted(stat.items())), Counter(str(r.get("2^(n/6) 3^j")) for r in res), f"{time.time() - t0:.0f} s", sep="\n", flush=True)


def main(fields, values, key, out, name, most=10**9):
    import b565_descent_zeros as bz

    d = json.load(open(values))
    try:
        amp, at, osc = bz.amplitude(fields)
    except KeyError:
        import higher_couplings_amplitude as h

        amp, osc = h.Amplitude(fields), set()
        at = {i: i for i in range(len(amp.al.tw))}
    L, vol, stat, rows, t0 = float(cr.lam()), {}, Counter(), [], time.time()
    for r in d[key][: int(most)]:
        q, v, e = (r["fields"], r.get("mu"), r.get("error") or 0) if isinstance(r, dict) else (r[0], r[1], (r[2] if len(r) > 2 and key.startswith("two") else 0))
        if v is None or osc & set(q) or (e or 0) > 100:
            stat["no stored value"] += 1
            continue
        ids = [at[i] for i in q]
        tw = [i for i in ids if amp.al.tw[i]]
        if len(tw) > 2:
            stat["four twist fields"] += 1
            continue
        ids = [*tw, *(i for i in ids if not amp.al.tw[i])]
        n, res = len(ids) - 3, None
        for o in cr.orders(amp, ids):
            f, n = cz.forms(amp, o)
            if not f:
                res = (0.0, Fr(0), None)
                break
            res = solve(f, n, vol, PRIMES if n < 3 else PRIMES[:5])
            if not isinstance(res, str) and isinstance(res[0], float):
                break
        x = abs(v) / L**n
        ok = not isinstance(res, str) and isinstance(res[0], float)
        if ok:
            s = max(3 * (e or 0) / L**n, 1e-6)
            stat[len(ids), len(tw), "agrees" if abs(abs(res[0]) - x) < s else "differs"] += 1
        else:
            stat[len(ids), len(tw), res if isinstance(res, str) else res[0]] += 1
        rows.append({"fields": list(map(int, q)), "stored / Lambda^n": x, "error": (e or 0) / L**n, "rule": abs(res[0]) if ok else None, "sum w lambda lambda": str(res[1]) if ok else str(res), "grid [sign, n, j]": cr.identify(abs(res[0])) if ok else None})
    json.dump({"content": name, "counts": [[str(k), v] for k, v in sorted(stat.items(), key=str)], "families": [[str(v)] for v in vol.values()], "rows": rows}, open(out, "w"), separators=(",", ":"))
    print(name, *(f"{k}: {v}" for k, v in sorted(stat.items(), key=str)), f"families {len(vol)}, {time.time() - t0:.0f} s", sep="\n  ", flush=True)
    for r in [r for r in rows if r["rule"] is None or abs(r["rule"] - r["stored / Lambda^n"]) > max(3 * r["error"], 1e-6)][:8]:
        print("    ", r, flush=True)


if __name__ == "__main__":
    table(*sys.argv[2:]) if sys.argv[1] == "table" else main(*sys.argv[1:])
