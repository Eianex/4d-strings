# ruff: noqa: E501
r"""Section 1 of the criteria (task coefficient-rule): is every stored value of degree 5 and 6 of the form 2^(n/6) 3^j Lambda^(k-3)?  And the exact quartics.

grid OUT.json                     nearest point of G1 (j = -1, 0, 1) and G0 (j = 0), distance in errors, chance of a hit (log r uniform), Bernoulli tail
quartics FIELDS.pkl VALUES.json   coefficient_rule.coefficient (Gamma functions only at the end: every step is a rational, 2^(p/6), 3^(q/2), Lambda) against `lambda`
"""

import json
import math
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import coefficient_rule as cr

DATA = Path(__file__).parent.parent / "data"
STEP = math.log(2) / 6


def distance(r, js):
    """(|r - g| for the nearest grid point g, n, j)."""
    out = []
    for j in js:
        n = math.log(r / 3.0**j) / STEP
        out += [(abs(r - 3.0**j * 2 ** (m / 6)), m, j) for m in (math.floor(n), math.ceil(n))]
    return min(out)


def chance(r, s, js):
    """Fraction of one period of log r inside +-2 s of a grid point."""
    h = 2 * s / r
    seg = sorted((x + k * STEP - h, x + k * STEP + h) for x in {j * math.log(3) % STEP for j in js} for k in (-1, 0, 1))
    tot, end = 0.0, 0.0
    for a, b in seg:
        a, b = max(a, end), min(b, STEP)
        if b > a:
            tot, end = tot + b - a, b
    return tot / STEP


def rows():
    exact = json.load(open(DATA / "coefficient_rule_five_551d.json"))["rows"]
    for r in exact:
        yield "M1", 5, r["twist"], abs(r["mu"]), max(r["spread"], 1e-9), "closed form"
    for name, f in (("M7", "real_w_0EF54B38C4FD_five16.json"), ("M3", "exact_higher_b565_five.json"), ("M3", "exact_higher_b565_six_new.json"), ("M3", "exact_higher_b565_six_two.json")):
        for r in json.load(open(DATA / f))["rows"]:
            if r.get("mu") is None or r["twist"] > 2:
                continue
            yield name, len(r["fields"]), r["twist"], abs(r["mu"]), max(r.get("error") or r.get("spread") or 0, 1e-9), r.get("method", "Monte Carlo")
    for r in json.load(open(DATA / "real_w_second_six.json"))["rows"]:
        v = [x for x in r["values"] if x["mu"] is not None]
        if v:
            x = min(v, key=lambda x: x["error"])
            yield "M2", 6, None, abs(x["mu"]), x["error"], "Monte Carlo"


def grid(out):
    L, seen, res = float(cr.lam()), set(), []
    for name, k, tw, mu, err, how in rows():
        key = (name, k, round(mu, 7))
        if key in seen:
            continue
        seen.add(key)
        r, s = mu / L ** (k - 3), err / L ** (k - 3)
        if r < 3 * s or r < 1e-6:
            res.append({"content": name, "degree": k, "twist": tw, "r": r, "error": s, "kind": "zero within the error"})
            continue
        row = {"content": name, "degree": k, "twist": tw, "r": r, "error": s, "how": how}
        for g, js in (("G1", (-1, 0, 1)), ("G0", (0,))):
            d, n, j = distance(r, js)
            row[g] = {"n": n, "j": j, "distance / error": round(d / s, 2) if s > 1e-8 else (0.0 if d < 1e-8 else 1e9), "chance": chance(r, s, js)}
        res.append(row)
    summary = {}
    for g in ("G1", "G0"):
        for sel, name in ((lambda r: True, "all"), (lambda r: r["how"].startswith("closed"), "closed form"), (lambda r: r["how"].startswith("Monte"), "Monte Carlo")):
            x = [r for r in res if g in r and sel(r)]
            hit = sum(r[g]["distance / error"] <= 2 for r in x)
            tail = [1.0]
            for r in x:
                p = r[g]["chance"]
                tail = [(tail[i] if i < len(tail) else 0) * (1 - p) + (tail[i - 1] * p if i else 0) for i in range(len(tail) + 1)]
            summary[f"{g}, {name}"] = {"different values": len(x), "hits within 2 errors": hit, "expected by chance": round(sum(r[g]["chance"] for r in x), 2), "chance of at least that many": sum(tail[hit:]), "more than 5 errors off": sum(r[g]["distance / error"] > 5 for r in x)}
    json.dump({"Lambda": L, "summary": summary, "rows": res}, open(out, "w"), separators=(",", ":"))
    for k, v in summary.items():
        print(k, v)
    print(Counter(r.get("kind", "value") for r in res))
    for r in res:
        if "G1" in r and r["G1"]["distance / error"] > 2:
            print("off", r["content"], r["degree"], r["twist"], round(r["r"], 6), r["error"], r["G1"])


def half(terms):
    """Exact value / (2 pi) of a sum of pieces int |w|^(-4/3) |1 + s w|^(-4/3) w^a (1 + s w)^b / (1 - s w), a + b <= 2. w -> 1/w keeps the measure and sends 1/(1 - s w)
    to 1 - 1/(1 - s w); w -> -s - w keeps the measure: so 1/(1 - s w) counts as 1/2 and w as -s/2 (in units of the integral without them); the rest is polynomial division."""
    tot, t = 0.0, Fr(-2, 3)
    for w, x, r in terms:
        im = [k for k in r if len(k) == 3]
        if len(im) != 1 or r != {(1, cr.O): t, im[0]: t}:
            return None
        s = -im[0][2]                                            # im = 1 + s w, the other image has the pole
        a, b, pole = x.get((1, cr.O), Fr(0)) - t, x.get(im[0], Fr(0)) - t, x.get((0, 1, s), Fr(0))
        if pole == 0:
            return None
        if pole != -1 or a < 0 or b < 0 or a + b > 2 or a.denominator * b.denominator != 1:
            return None
        # q(w) = w^a (1 + s w)^b = q(s) + (1 - s w)(c0 + c1 w)
        q = [Fr(0)] * 3
        for k in range(int(b) + 1):
            q[int(a) + k] += math.comb(int(b), k) * s**k
        at = sum(y * s**k for k, y in enumerate(q))              # value at the pole, 1 / s = s
        c1 = -s * q[2]
        c0 = -s * (q[1] - c1)
        assert at + c0 == q[0]
        tot += w.real * float(at / 2 + c0 - c1 * Fr(s, 2))
    one = cr.exact_cover({(1, cr.O): (t, t), (0, 1, -1): (t, t)}, (1,), {})
    return tot * cr.number(one) / (2 * math.pi)


def quartics(fields, values):
    import b565_descent_zeros as bz
    import coefficient_rule_value as cv
    import coefficient_rule_zero as cz

    try:
        amp, at, osc = bz.amplitude(fields)
    except KeyError:
        import higher_couplings_amplitude as h

        amp, osc = h.Amplitude(fields), set()
        at = {i: i for i in range(len(amp.al.tw))}
    vol, L, stat, worst, look = {}, float(cr.lam()), Counter(), 0.0, Counter()
    d = json.load(open(values))
    for q, v, *m in d["lambda"]:
        if m:                                                    # files of contents 28 and 2: [fields, sign, n], value sign Lambda 2^(n/6)
            v = 0.0 if m[0] is None else v * L * 2 ** (m[0] / 6)
        v = v[0] if isinstance(v, list) else v
        if osc & set(q):
            stat["oscillator state"] += 1
            continue
        ids = [at[i] for i in q]
        tw = [i for i in ids if amp.al.tw[i]]
        if len(tw) > 2:
            stat["four twist fields"] += 1
            continue
        got = None
        for o in cr.orders(amp, [*tw, *(i for i in ids if not amp.al.tw[i])]):
            try:
                x = cr.coefficient(amp, o)
            except AssertionError:
                continue
            if x is not None and x[0] is not None:
                got = complex(x[0]).real
                break
        if got is None:
            for o in cr.orders(amp, [*tw, *(i for i in ids if not amp.al.tw[i])]):
                got = half(cz.forms(amp, o)[0])
                if got is not None:
                    stat[len(tw), "by w -> 1/w"] += 1
                    break
        if got is None:                                          # a simple pole on one side only: the rational functional of coefficient_rule_value (not a proof)
            y = cv.solve(cz.forms(amp, [*tw, *(i for i in ids if not amp.al.tw[i])])[0], 1, vol)
            if not isinstance(y, str) and isinstance(y[0], float):
                got = y[0] * L
                stat[len(tw), "by the rational functional, not by exact integration"] += 1
        if got is None:
            stat[len(tw), "not solved"] += 1
            look["not solved", round(abs(v) / L, 8)] += 1
            continue
        d = abs(abs(got) - abs(v))
        worst = max(worst, d if d < 1e-5 else 0)
        if m and v:
            stat[len(tw), "integer n equal"] += (cr.identify(abs(got) / L) or [0, None, None])[1:] == (m[0], 0) or list((cr.identify(abs(got) / L) or [0, None, None])[1:]) == [m[0], 0]
        stat[len(tw), "agrees" if d < 1e-5 else "differs"] += 1
        if d >= 1e-5:
            look["ratio", round(got / v, 6) if v else (got, v)] += 1
        if abs(v) > 1e-6 and distance(abs(got) / L, (0,))[0] > 1e-9:
            look["off", round(abs(got) / L, 9), str(cr.identify(abs(got) / L))] += 1
        if abs(v) > 1e-6 and d < 1e-5:
            stat[len(tw), "sign " + ("equal" if got * v > 0 else "opposite")] += 1
            stat[len(tw), "on G0" if distance(abs(got) / L, (0,))[0] < 1e-9 else "off G0"] += 1
    print(fields.split("/")[-1], {str(k): v for k, v in sorted(stat.items(), key=str)}, f"largest difference {worst:.1e}", dict(look.most_common(8)), flush=True)


if __name__ == "__main__":
    {"grid": grid, "quartics": quartics}[sys.argv[1]](*sys.argv[2:])
