# ruff: noqa: E501
r"""681DC3917E31 (M12), character 3: the coefficients of degree 5 and more of m12_vacuum.py, calculated instead of drawn (task m12-higher).

prints LABELS FIELDS MAP ZEROS.json DEG OUT.jsonl       fingerprints (m12_higher_zero.fingerprint) of enough monomials of every hidden invariant with at most two twist fields, one more as a check
classes PRINTS.jsonl OUT.json                           zeros and groups of monomials whose coefficients have an exact ratio
values CLASSES.json OUT.jsonl VALUES.json              weighted means and the exact numbers
integrate FIELDS PRINTS.jsonl CLASSES.json OUT.jsonl SAMPLES SEED SECONDS [ORDERS]    Monte Carlo of one member of every group, over Lambda^(k - 3)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/m12_higher.py MODE ...
"""

import itertools
import json
import os
import random
import sys
import time
from collections import defaultdict

import coefficient_rule as cr
import higher_couplings_mc as mc
import m12_higher_zero as hz
import m12_vacuum as mv
import numpy as np
import real_w as rw


def products(tab):
    """{multiplets: (columns, monomials, matrix monomials x columns)} of the unknown invariants."""
    by = defaultdict(list)
    for a, i in enumerate(tab.ids):
        by[i].append(a)
    out = {}
    for i, cs in by.items():
        ts = sorted({int(t) for a in cs for t in tab.cols[a][0]})
        m = np.zeros((len(ts), len(cs)))
        for k, a in enumerate(cs):
            for t, x in zip(*tab.cols[a], strict=True):
                m[ts.index(int(t)), k] = x
        out[i] = cs, ts, m
    return out


def chosen(m, more=1):
    """Rows of m of full rank, and MORE further rows, large ones first."""
    rows, order = [], sorted(range(len(m)), key=lambda k: -np.abs(m[k]).max())
    for k in order:
        if np.linalg.matrix_rank(m[[*rows, k]], tol=1e-7) > len(rows):
            rows.append(k)
    return rows + [k for k in order if k not in rows and np.abs(m[k]).max() > 1e-7][:more]


def orders(amp, ids, most=60, seed=0):
    tw = [i for i in ids if amp.al.tw[i]]
    ev = [i for i in ids if not amp.al.tw[i]]
    if tw:
        p = [(*t, c, *r) for c in sorted(set(ev)) for t in (tw, tw[::-1]) for r in [tuple(mv_less(ev, c))]]
    else:
        p = sorted(set(itertools.permutations(ids)))
    random.Random(seed).shuffle(p)
    return p[:most]


def mv_less(q, x):
    q = list(q)
    q.remove(x)
    return q


def pieces(amp, o):
    return {k: v for k, v in mc.pieces(amp, o)[0].items() if abs(v) > 1e-12}


def prints(labels, fields, mapp, zf, deg, out):
    p = mv.Plain(labels, int(deg))
    tab = mv.Table(p, mapp, zf)
    ex = tab.exact
    amp, *_ = rw.load(fields)
    done = {tuple(r["product"]) for r in map(json.loads, open(out))} if os.path.exists(out) else set()
    t0 = time.time()
    for ids, (cs, ts, m) in products(tab).items():
        f = ex.expand(tab.mono[ts[0]])[0]
        nt = sum(amp.al.tw[i] for i in f)
        if ids in done or nt > 2:
            continue
        rows = []
        for k in chosen(m):
            f = tab.mono[ts[k]]
            q = ex.expand(f)[0]
            ph = np.prod([next(iter(ex.vec[j].values())) for j in f])
            o = orders(amp, q)[0]
            acc = pieces(amp, o)
            fp = np.zeros((3, 2)) if not acc else hz.cover(acc, len(q) - 3, 3) if nt and len(q) > 7 else hz.fingerprint(acc, len(q) - 3, nt > 0)      # degree 8 with twist fields: only the group of the cover
            rows.append({"names": [p.c.name[j] for j in f], "fields": list(map(int, q)), "phase": [ph.real, ph.imag], "row": m[k].tolist(), "pieces": len(acc),
                         "print": [[complex(z).real, complex(z).imag] for z in fp[:, 0]], "size": [abs(z) for z in fp[:, 1]]})
        with open(out, "a") as h:
            h.write(json.dumps({"product": list(ids), "degree": len(ids), "twist": int(nt), "columns": cs, "monomials": rows}) + "\n")
        print(ids, nt, [[round(r["print"][0][0], 5), f"{abs(r['print'][0][0]) / max(r['size'][0], 1e-300):.1e}"] for r in rows], f"{time.time() - t0:.0f} s", flush=True)


def classes(prs, out, tol=1e-8):
    rows = [json.loads(x) for x in open(prs)]
    zero, groups = [], []
    for r in rows:
        for q in r["monomials"]:
            v, s = np.array([complex(*z) for z in q["print"]]), np.array(q["size"])
            tag = {"product": r["product"], "degree": r["degree"], "twist": r["twist"], "names": q["names"], "fields": q["fields"], "pieces": q["pieces"]}
            if not s.any() or (np.abs(v) < 1e-11 * s).all():
                zero.append(tag)
                continue
            for g in groups:
                if g["degree"] == r["degree"] and (r["degree"] < 8 or g["members"][0]["twist"] == r["twist"]):
                    x = v / g["print"]
                    if np.abs(x / x[0] - 1).max() < tol:
                        g["members"].append({**tag, "ratio": float(x[0].real)})
                        assert abs(x[0].imag) < 1e-7 * abs(x[0])
                        break
            else:
                groups.append({"degree": r["degree"], "print": v, "members": [{**tag, "ratio": 1.0}]})
    for g in groups:
        g["print"] = [[z.real, z.imag] for z in g["print"]]
    json.dump({"note": "Monomials of W of 681DC3917E31 with at most two twist fields: zero = the symmetrised integrand vanishes identically; members of a group have coefficients (d^k W) in the given exact ratio.", "zero": zero, "groups": groups}, open(out, "w"), separators=(",", ":"))
    for d in sorted({r["degree"] for r in rows}):
        n = [r for r in rows if r["degree"] == d]
        z = sum(x["degree"] == d for x in zero)
        g = [x for x in groups if x["degree"] == d]
        print("degree", d, "products", len(n), "invariants", sum(len(r["columns"]) for r in n), "monomials", sum(len(r["monomials"]) for r in n), "zero", z, "groups", len(g), "products of all zero monomials", sum(all(any(x["fields"] == q["fields"] for x in zero) for q in r["monomials"]) for r in n), "ratios", sorted({round(abs(m["ratio"]), 6) for x in g for m in x["members"]}), flush=True)


def montecarlo(amp, o, samples, seed):
    """(value over Lambda^(k-3), error, seconds) for one ordering, on the z plane when it is possible."""
    import coefficient_rule_mc as cm

    n, t0 = len(o) - 3, time.time()
    try:
        cr.plane(amp, o)
        v, e, _ = cm.run(amp, o, seed, 20, samples // 20)
    except AssertionError:
        v, e, _, _ = mc.amplitude(amp, o, samples, seed=seed)
    L = float(cr.lam()) ** n
    return complex(v).real / L, float(e) / L, time.time() - t0


def integrate(fields, cls, out, samples, seed, seconds, only=None, pilot=40000, target=0.0):
    """One line per run; the ordering (among the members of the group) with the least error x sqrt(time) in a pilot run is integrated. TARGET: relative error at which a group is left alone."""
    amp, *_ = rw.load(fields)
    old = defaultdict(list)
    for r in map(json.loads, open(out)) if os.path.exists(out) else ():
        if r["error"]:
            old[r["group"]].append(r)
    t0 = time.time()
    for k, g in enumerate(json.load(open(cls))["groups"]):
        if time.time() - t0 > float(seconds) or (only and k not in map(int, only.split(","))) or any(r["seed"] == int(seed) for r in old[k]):
            continue
        if old[k] and float(target):
            w = np.array([r["error"] ** -2 for r in old[k]])
            x = (w @ [r["value"] for r in old[k]]) / w.sum()
            if w.sum() ** -0.5 < float(target) * max(abs(x), 0.05):
                continue
        cand = []
        for m in sorted(g["members"], key=lambda m: (m["twist"], m["pieces"]))[:6]:
            for o in orders(amp, m["fields"], 24, int(seed)):
                acc = pieces(amp, o)
                cand.append((-round(min(mc.margin(acc, len(o) - 3, m["twist"] > 0), 0.3), 2), len(acc), len(cand), o, m))
        cand = [c for c in sorted(cand, key=lambda c: c[:3])[:5] if c[0] < -0.05]
        r = {"group": k, "degree": g["degree"], "seed": int(seed), "value": None, "error": None}
        if cand:
            test = []
            for c in cand:
                _, e, dt = montecarlo(amp, c[3], int(pilot), int(seed) + 77)
                test.append((e / abs(c[4]["ratio"]) * dt**0.5, len(test)))
            c = cand[min(test)[1]]
            v, e, dt = montecarlo(amp, c[3], int(float(samples)), int(seed))
            r |= {"value": v / c[4]["ratio"], "error": e / abs(c[4]["ratio"]), "order": list(map(int, c[3])), "twist": c[4]["twist"], "margin": -c[0], "samples": int(float(samples)), "seconds": round(dt, 1)}
        with open(out, "a") as h:
            h.write(json.dumps(r) + "\n")
        print(k, len(g["members"]), g["degree"], r.get("twist"), r.get("margin"), r["value"], r["error"], r.get("seconds"), f"{time.time() - t0:.0f} s", flush=True)


EXACT = {0: (-0.5, "closed form"), 1: (2**-0.5, "closed form"), 2: (0.5, "integral, number recognised"), 3: (0.5, "closed form"), 4: (0, "closed form"), 5: (1 / 6, "closed form"), 6: (-(2 ** (-1 / 3)), "integral, number recognised"),
         7: (2 ** (-7 / 6), "integral, number recognised"), 8: (1 / 6, "closed form"), 9: (-(2 ** (-7 / 6)), "integral, number recognised"), 10: (1 / 6, "closed form"), 11: (-0.5, "closed form")}  # groups of degree 5 and 6


def values(cls, runs, out):
    """Weighted mean of the runs of every group; the exact numbers of degree 5 and 6 where they are known (each must agree with its runs within 3.5 errors)."""
    r = defaultdict(list)
    for q in map(json.loads, open(runs)):
        if q["error"]:
            r[q["group"]].append((q["value"], q["error"]))
    g, o, far = json.load(open(cls))["groups"], {}, []
    for k in range(len(g)):
        if k in r:
            w = np.array([e**-2 for _, e in r[k]])
            v, e = float(w @ [a for a, _ in r[k]] / w.sum()), float(w.sum() ** -0.5)
            chi = max(abs(b - v) / s for b, s in r[k])
            if chi > 3:
                far.append((k, round(chi, 1), r[k]))
        if k in EXACT:
            assert k not in r or abs(v - EXACT[k][0]) < 3.5 * e, (k, v, e)
            o[k] = [EXACT[k][0], 0.0, EXACT[k][1]]
        elif k in r:
            o[k] = [v, e, "integral"]
    json.dump(o, open(out, "w"))
    print("groups with a value", len(o), "of", len(g), "runs that disagree by more than 3 errors", far)


def control(fields, values, key, out, most=10**9):
    """Fingerprints against stored coefficients (a list of [fields, value] or rows with fields and mu; "ten" = the exact quartics of a map file): false zeros, wrong ratios, zeros not seen."""
    import pickle

    if key == "ten":
        amp, *_ = rw.load(fields)
        rows = [(list(t), z, 0) for t, z in pickle.load(open(values, "rb"))["ten"].items() if len(t) == 4]
    else:
        import b565_descent_zeros as bz
        import higher_couplings_amplitude as h

        try:
            amp, at, _ = bz.amplitude(fields)
        except KeyError:                                       # the files of contents 28 and 2 use the numbers of the amplitude
            amp, at = h.Amplitude(fields), None
        rows = [(r["fields"], r["mu"], r.get("error", r.get("spread", 0))) if isinstance(r, dict) else (r[0], r[1], r[2] if len(r) > 2 else 0) for r in json.load(open(values))[key]]
    if key != "ten" and at:
        rows = [([at[i] for i in q], v, e) for q, v, e in rows]
    groups, stat, worst = {}, {"twist fields 0": 0, "twist fields 2": 0, "zero, stored zero": 0, "false zeros": 0, "stored zeros not seen": 0, "groups": 0, "ratios compared": 0, "wrong ratios": 0}, 0.0
    for q, v, e in rows[: int(most)]:
        nt = sum(amp.al.tw[i] for i in q)
        if nt > 2 or v is None:
            continue
        stat[f"twist fields {nt}"] += 1
        v = abs(complex(v))
        acc = pieces(amp, orders(amp, q)[0])
        f = hz.fingerprint(acc, len(q) - 3, nt > 0) if acc else np.zeros((3, 2))
        if (np.abs(f[:, 0]) <= 1e-11 * np.abs(f[:, 1])).all():
            stat["zero, stored zero" if v < max(1e-5, 4 * (e or 0)) else "false zeros"] += 1
            continue
        stat["stored zeros not seen"] += v < 1e-5
        k = tuple(np.round((f[1:, 0] / f[0, 0]).real, 6))
        if k in groups:
            x = v / abs(f[0, 0]) - groups[k]
            stat["ratios compared"] += 1
            stat["wrong ratios"] += abs(x) > max(1e-5 * abs(groups[k]), 4 * (e or 0) / abs(f[0, 0]), 1e-7)
            worst = max(worst, abs(x) / max(groups[k], 1e-9))
        else:
            groups[k] = v / abs(f[0, 0])
    stat["groups"] = len(groups)
    res = {"fields": fields.split("/")[-1], "values": values.split("/")[-1], **{k: int(v) for k, v in stat.items()}, "largest relative difference inside a group": worst}
    print(json.dumps(res), flush=True)
    with open(out, "a") as h:
        h.write(json.dumps(res) + "\n")


def table(p, mapp, zf, prs, cls, vals):
    """m12_vacuum.Table with the calculated values put into the known part and only the rest left free. VALS: {group: [value over Lambda^(k-3), error, how]}; a missing group stays free.
    tab.err: relative error of every column put in, tab.check: largest misfit of the extra monomials (of their size)."""
    from math import factorial

    tab = mv.Table(p, mapp, zf)
    d, v = json.load(open(cls)), {int(k): x for k, x in json.load(open(vals)).items()} if vals else {}
    val = {tuple(z["fields"]): (0.0, 0.0) for z in d["zero"]}
    for k, g in enumerate(d["groups"]):
        if k in v:
            for m in g["members"]:
                val[tuple(m["fields"])] = v[k][0] * m["ratio"], abs(v[k][1] * m["ratio"])
    pr = {tuple(r["product"]): r for r in map(json.loads, open(prs))}
    drop, tab.check, tab.err, tab.put = set(), 0.0, {}, {}
    for ids, (cs, ts, m) in products(tab).items():
        r = pr.get(ids)
        if r is None or not all(tuple(q["fields"]) in val for q in r["monomials"][: len(cs)]):
            continue
        a, b, e = [], [], []
        for q in r["monomials"]:
            if tuple(q["fields"]) not in val:
                continue
            x, dx = val[tuple(q["fields"])]
            f = np.prod([factorial(q["fields"].count(i)) for i in set(q["fields"])])
            u = mv.SCALE ** (len(ids) - 3) / f
            a.append(q["row"])
            b.append(complex(*q["phase"]) * x * u)
            e.append(dx * u)
        a, b = np.array(a), np.array(b)
        z = np.linalg.lstsq(a, b, rcond=1e-9)[0]
        size = max(np.abs(b).max(), 1e-300)
        tab.check = max(tab.check, float((np.abs(a @ z - b) - 4 * np.array(e)).max() / size))
        tab.known[ts] += m @ z
        drop |= set(cs)
        for k, c in enumerate(cs):
            tab.put[c] = ids, complex(z[k]) / mv.SCALE ** (len(ids) - 3)
    keep = [a for a in range(len(tab.cols)) if a not in drop]
    tab.cols, tab.deg, tab.ids = ([x[a] for a in keep] for x in (tab.cols, tab.deg, tab.ids))
    return tab


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
