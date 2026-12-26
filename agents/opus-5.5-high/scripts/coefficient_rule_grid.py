# ruff: noqa: E501
r"""Section 1 of the criteria (task coefficient-rule): is every stored value of degree 5 and 6 of the form 2^(n/6) 3^j Lambda^(k-3)?  And the exact quartics.

grid OUT.json                     nearest point of G1 (j = -1, 0, 1) and G0 (j = 0), distance in errors, chance of a hit (log r uniform), Bernoulli tail
quartics FIELDS.pkl VALUES.json   coefficient_rule.coefficient (Gamma functions only at the end: every step is a rational, 2^(p/6), 3^(q/2), Lambda) against `lambda`
"""

import json
import math
import sys
from collections import Counter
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
            if r.get("mu") is None or "W" not in r.get("in", ["W"]) or r["twist"] > 2:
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


def quartics(fields, values):
    import b565_descent_zeros as bz

    amp, at, osc = bz.amplitude(fields)
    L, stat, worst = float(cr.lam()), Counter(), 0.0
    for q, v in json.load(open(values))["lambda"]:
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
            if x is not None:
                got = x[0]
                break
        if got is None:
            stat[len(tw), "not solved"] += 1
            continue
        d = abs(abs(got) - abs(v))
        worst = max(worst, d if d < 1e-5 else 0)
        stat[len(tw), "agrees" if d < 1e-5 else "differs"] += 1
        if abs(v) > 1e-6 and d < 1e-5:
            stat[len(tw), "sign " + ("equal" if got * v > 0 else "opposite")] += 1
            stat[len(tw), "on G0" if distance(abs(got) / L, (0,))[0] < 1e-9 else "off G0"] += 1
    print(fields.split("/")[-1], {str(k): v for k, v in sorted(stat.items(), key=str)}, f"largest difference {worst:.1e}", flush=True)


if __name__ == "__main__":
    {"grid": grid, "quartics": quartics}[sys.argv[1]](*sys.argv[2:])
