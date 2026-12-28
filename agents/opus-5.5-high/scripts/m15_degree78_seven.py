# ruff: noqa: E501
r"""The coefficient rule at degree 7 (four integrations) on every stored product of M15 with at most two twist fields (task m15-degree78).

For every class of data/m15_exact_coefficients.json of degree 7: T modulo 7, 13, 19, 31 in up to three orderings, V from a convergent representative of H when there is one, and the amplitude itself (`direct`) when the
orderings of m4_exact_coefficients had no convergent picture.  Stored integrals are the control: they were made without the rule.
Run: python FILE FIELDS LABELS OUT.json [SECONDS]
"""

import json
import sys
import time

import m15_exact_coefficients as mx

mx.register()
import m1_m4_vacuum as mv  # noqa: E402
import m12_higher as mh  # noqa: E402
import m15_degree78_rule as mr  # noqa: E402
import real_w as rw  # noqa: E402


def rule(amp, ids, tries=3, samples=400000):
    """[{ordering, T, chance, w0, V, error, value}]"""
    out = []
    os = [(len(mh.pieces(amp, o)), o) for o in mh.orders(amp, ids, 40)]
    if any(k == 0 for k, _ in os):
        return "zero: no pieces"
    done = set()
    for _, o in sorted(os):
        if len(out) == tries:
            break
        if amp.al.tw[o[0]] and (o[2], o[0]) in done:
            continue
        done.add((o[2], o[0]))
        x = mr.setup(amp, o)
        if x is None:
            return "zero: no right form"
        t, res, ch = mr.rational(x)
        w0 = float(x[0][0][0].real)
        r = {"order": list(map(int, o)), "T": None if t is None else str(t), "residues": res, "chance": ch, "w0": w0, "V": None}
        if t is not None and t != 0:
            v = mr.volume(x, samples)
            if v:
                r |= {"V": v[0][0], "error of V": v[0][1], "monomials": len(v[0][2]), "value": v[0][0] * float(t) * w0, "error": abs(v[0][1] * float(t) * w0)}
        out.append(r)
    return out


def main(fields, labels, out, seconds="1e9", degree="7"):
    amp, *_ = rw.load(fields)
    from generic_count_zeros import Rule

    ru, c = Rule(fields, ""), mv.Model(labels).c
    rows = [r for r in json.loads(mx.FILE.read_text())["rows"] if r["degree"] == int(degree) and r["twist fields"] <= 2]
    res, seen, t0 = [], {}, time.time()
    for r in rows:
        ids = tuple(sorted(ru.at[tuple(c.q[c.name.index(z)].tolist())][0] for z in (r["F of"], *r["vevs"])))
        if ids in seen or time.time() - t0 > float(seconds):
            continue
        got = seen[ids] = rule(amp, ids)
        d = None
        if r["r"] is None:                                                 # the amplitude itself with the diverging collision averaged over rotations
            for o in mh.orders(amp, ids, 40):
                x = mr.setup(amp, o)
                if x and mr.bad(x) is not None and (d := mr.direct(x, 1000000, 1)) is not None:
                    break
        res.append({"F of": r["F of"], "vevs": r["vevs"], "ids": list(map(int, ids)), "twist fields": r["twist fields"], "stored": r["r"], "stored error": r["error"], "direct": d, "rule": got})
        print(r["F of"], " ".join(r["vevs"]), "stored", r["r"] and round(r["r"], 4), r["error"] and round(r["error"], 4), "direct", d and [round(float(q), 4) for q in d], "rule", got if isinstance(got, str) else [(g["T"], f"{g['chance']:.0e}", round(g["w0"], 4), g["V"] and round(float(g["V"]), 2), g.get("value") and round(float(g["value"]), 4)) for g in got], f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"), indent=0, default=float)


if __name__ == "__main__":
    main(*sys.argv[1:])
