# ruff: noqa: E501
"""551D40AD725A, character 39: the vacuum with the real W as far as it is known (task 551d-real).

W_R: exact cubic and quartic coefficients of the table; the ten computed degree-5 coefficients (data/structure_551d_degree5.json and _degree5_high.json,
table coefficient = 1.12^2 mu); the 76 monomials of degree 5 to 9 that the level-sum rule sets to zero taken out (data/structure_551d_zeros.json); the rest drawn
with the hidden invariance kept. VARIANT: Z0, Z+, Z- (tenth coefficient zero; the nine at the central value, moduli +2 sigma, -2 sigma), N0, N+, N- (tenth at its
central value 0.0006, +2 sigma, -2 sigma, the nine as before). WDRAW: A0 = the draw of the certificate (seed 1, high 1002, law A); A<seed> = law A (moduli
uniform in 0.5 to 1.5); B<seed> = law B (moduli log-uniform in 1/3 to 3); free phase.

old     X.pkl OUT.jsonl                            the old stored point as a zero of the drawn W (variant D0: nothing computed put in), for controls
seven   X.pkl OUT.jsonl VARIANTS WDRAWS [STARTS]   zeros of degree 7 from the stored point with (112,0) off, with (69,0) off, as it is (38 on) and with random
                                                   off fields put on; each certified in 113 bits (finish_quad) with the cost of 551d-chosen
carry   X.pkl POINTS.jsonl TAG OUT.jsonl VARIANTS [WDRAWS]   a certified zero followed to other variants (same draw) and other draws (same variant)
support X.pkl POINTS.jsonl TAG OUT.jsonl WDRAWS [TRIES] [VARIANT] [K] [OFF]   zeros of other draws (- = the same), of a higher degree K or with the fields OFF ("name;name")
                                                   switched off, on exactly the support of a certified zero (D-flat starts, the support held)
descend X.pkl POINTS.jsonl TAG SECONDS OUT.jsonl   joint descent along the flat set from a certified zero of `seven` (chosen_551d_descent.descend on W_R)
climb   X.pkl POINTS.jsonl TAG OUT.jsonl [KTOP]    the zero followed to degree 8, 9, 10 with the same W_R
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE COMMAND ...
"""

import gzip
import json
import sys
import time

import a2cubed_alist_walk as aw
import b565_degree9_solve as so
import b565_top_rule_true as tz
import chosen_551d_descent as cd
import chosen_551d_solve as cs
import climb_551d as cl
import numpy as np

DATA = cs.ru.DATA
BEST, TAG = DATA / "chosen_551d_cert_degree7_best.json.gz", "seed 1 start 1 | joint descent"
GST = 1.12
TENTH = ("(0, 5)", "(56, 0)", "(69, 0)", "(123, 0)", "(131, 0)")
ZS = aw.so.zs
SETUP = cs.setup


def law_b(rng, n):
    return np.exp(rng.uniform(-np.log(3), np.log(3), n)) * np.exp(2j * np.pi * rng.random(n))


def five(d, variant):
    """{exponent row: table coefficient or None (taken out)} of the ten degree-5 monomials for a variant."""
    keys = [str(a) for a in d["keys"]]
    at = {int(i): a for a, i in enumerate(d["ids"])}
    high = json.load(open(DATA / "structure_551d_degree5_high.json"))
    sg = {"0": 0, "+": 2, "-": -2}[variant[1]]
    out = {}
    for r in json.load(open(DATA / "structure_551d_degree5.json"))["rows"]:
        e = np.zeros(d["n"], int)
        for f in r["fields"]:
            e[at[f]] += 1
        mu, err = r["mu"], r["error"]
        if (h := high.get(str(r["fields"]))) is not None:
            mu, err = h["mean"], h["error of the mean"]
        tenth = tuple(sorted(keys[i] for i in np.flatnonzero(e))) == tuple(sorted(TENTH))
        if tenth:
            val = None if variant[0] == "Z" else mu + sg * err
        else:
            val = mu * (1 + sg * err / abs(mu))
        out[tuple(e.tolist())] = None if val is None else GST**2 * val
    assert len(out) == 10 and sum(v is None for v in out.values()) == (variant[0] == "Z")
    return out


def build(path, variant="Z0", wdraw="A0", k=7, show=True):
    """(d, m, p) with W_R of a variant and a draw; the mass tensors of p follow the law of the draw (set by cl.law)."""
    lw, seed = wdraw[0], int(wdraw[1:])
    old = ZS.coefficient
    try:
        if lw == "B":
            ZS.coefficient = law_b
        d, m, p = SETUP(path, 1, 1002, k) if wdraw == "A0" else SETUP(path, seed, None, k)
    finally:
        ZS.coefficient = old
    if variant == "D0":                                                  # the drawn W of the old certificate, untouched (controls at the old stored point)
        cl.law(lw)
        return d, m, p
    x, c = np.asarray(m.x), np.asarray(m.c).copy()
    gone = {tuple(r) for r in json.load(open(DATA / "structure_551d_zeros.json"))["zero monomials (exponents of the 62 fields)"]}
    val = five(d, variant)
    keep, put = np.ones(len(x), bool), 0
    for i, r in enumerate(map(tuple, x.tolist())):
        if r in gone or (r in val and val[r] is None):
            keep[i] = False
        elif r in val:
            c[i], put = val[r], put + 1
    assert put == 10 - (variant[0] == "Z"), put
    m.x, m.c = x[keep], c[keep]
    m.seen = m.xold = None
    cl.law(lw)
    if show:
        z = tz.sharp(m)
        print(f"W_R {variant} {wdraw} degree {k}: monomials {len(m.x)} by degree {[int((m.x.sum(1) == j).sum()) for j in range(3, k + 1)]}, taken out {int((~keep).sum())}, computed put in {put},"
              f" hidden invariance: largest change of a coefficient by the projection {float(np.abs(z - m.c).max()):.1e}", flush=True)
    return d, m, p


def clean(m, v, show=True):
    """On a support that leaves U(1) directions unbroken, D = 0 needs xi to vanish along them. Three entries of the stored xi are rounding noise (1e-17 instead of 0):
    the part of xi along the unbroken directions is removed if it is below 1e-13 (otherwise the support has no D-flat point and this stops). Returns the directions."""
    q = np.asarray(m.Q)[v != 0]
    s, vt = np.linalg.svd(q)[1:]
    null = vt[int((s > 1e-9 * s[0]).sum()):]
    xi = np.array(m.xi, float)
    for u in null:
        c = float(u @ xi)
        assert abs(c) < 1e-13, ("xi does not vanish along an unbroken U(1)", c)
        xi = xi - c * u
    if len(null) and show:
        print(f"    unbroken U(1) directions on this support: {len(null)}; xi along them before the projection: {[float(u @ np.asarray(m.xi)) for u in null]}", flush=True)
    m.xi = xi
    return null


def finish(d, m, p, x, k, tag, h, extra):
    """b565_degree9_solve.finish_quad; on a support with an unbroken U(1) the 113-bit code cannot work (Q is a rounded orthonormal basis, so the rank of the support
    is 14 by rounding): the double-precision zero is written and its certificate is the one of real_551d_mp.cert, which uses the integer charges."""
    free = clean(m, x, False)
    if not len(free):
        return so.finish_quad(d, m, p, x, k, tag, h, extra)
    so.lm(m, x, k, steps=0)
    e = float(np.abs(tz.system(m, x, k)[0]).max())
    V = float((m.residual(np.r_[x.real, x.imag], k)[0] ** 2).sum())
    a, b = m.broken(x)
    rec = {"tag": tag, "degree": k, "V": V, "relative residual": e, "relative residual of D": None, "on": int((x != 0).sum()), "generators": [a, b], "U(1) rank": int(np.linalg.matrix_rank(m.Q[x != 0], 1e-8)),
           "largest vev": float(np.abs(x).max()), "least vev": float(np.abs(x[x != 0]).min()), "solved": bool(e < 1e-9), "certified in 113 bits": False, "unbroken U(1) directions": len(free), **extra}
    if rec["solved"]:
        rec["numbers"] = so.numbers(d, m, p, x, k, 1e-30)
        rec["v"] = [[z.real, z.imag] for z in x.tolist()]
    cd.write(h, rec)
    print("   ", tag, f"double precision only: V {V:.0e} relative {e:.0e} on {rec['on']} gen {a}/{b}", "zero in double precision, one U(1) unbroken" if rec["solved"] else "not a zero", flush=True)
    return rec


FORCED = ["(69, 0)", "(76, 2)", "(59, 2)", "(27, 2)"]                     # with (69,0) off the D equations force the other three to zero (linear programs, exact xi)


def stored(d):
    c = json.load(gzip.open(BEST))
    keys = [str(a) for a in d["keys"]]
    at = {a: i for i, a in enumerate(keys)}
    v = np.zeros(d["n"], complex)
    for f, (a, b) in zip(c["fields"], c["points"][TAG]["v"], strict=True):
        v[at[f["name"]]] = float(a) + 1j * float(b)
    return v, keys, at


def seven(path, out, variants, wdraws, starts=4, k=7):
    k = int(k)
    with open(out, "a", encoding="utf8") as h:
        for variant in variants.split(","):
            for wdraw in wdraws.split(","):
                d, m, p = build(path, variant, wdraw, k)
                cd.K = k
                v0, keys, at = stored(d)
                rng = np.random.default_rng(77)
                kinds = [("112 off", ["(112, 0)"]), ("69+3 off", FORCED), ("38 on", [])]
                for s in range(int(starts)):
                    name, off = kinds[s % 3] if s < 3 else (f"112 off, off fields on {s}", ["(112, 0)"])
                    if name == "38 on" and variant[0] == "Z":
                        continue
                    v = v0.copy()
                    for f in off:
                        v[at[f]] = 0
                    if s >= 3:
                        z = np.flatnonzero(v == 0)
                        z = z[z != at["(112, 0)"]]
                        pick = rng.choice(z, rng.integers(2, 8), replace=False)
                        v[pick] = 10 ** rng.uniform(-5, -3, len(pick)) * np.exp(2j * np.pi * rng.random(len(pick)))
                    t0 = time.time()
                    m.xi = np.asarray(d["xi"], float).copy()
                    clean(m, v)
                    x, e, gone, put, left = cs.zero(m, v, k, rng, log=print)
                    tag = f"real {variant} {wdraw} degree {k} | {name}"
                    extra = {"variant": variant, "wdraw": wdraw, "start": name, "switched off by the solver": [keys[i] for i in gone], "switched on by the solver": [keys[i] for i in put],
                             "moved from the stored point": float(np.abs(np.abs(x) - np.abs(v0)).max()), "off against the stored point": [keys[i] for i in np.flatnonzero((v0 != 0) & (x == 0))],
                             "on against the stored point": [keys[i] for i in np.flatnonzero((v0 == 0) & (x != 0))]}
                    print(tag, f"misfit {e:.1e} on {(x != 0).sum()} moved {extra['moved from the stored point']:.3f} off {extra['off against the stored point']} on {extra['on against the stored point']} left {left[:6]} {time.time() - t0:.0f} s", flush=True)
                    if not (e < 1e-8 and np.abs(x).max() < 0.6):
                        cd.write(h, {"tag": tag, "degree": k, "solved": False, "misfit": e, "left": [[keys[i], z] for i, z in left], "on": int((x != 0).sum()), **extra})
                        continue
                    rec = finish(d, m, p, x, k, tag, h, extra)
                    if rec["solved"]:
                        c = cd.cost(d, p, np.array([complex(*a) for a in rec["v"]]))
                        cd.write(h, {"tag": tag + " | cost", "cost": c[0], "parts": c[1], "brief": cd.brief(c[2])})
                        print("    cost", round(c[0], 2), c[1], json.dumps(cd.brief(c[2])), flush=True)


def old(path, out):
    """The old stored point as a record of the drawn W (variant D0), for the controls of real_551d_mp.py."""
    d, m, p = build(path, "D0", "A0", 7)
    v0, _, _ = stored(d)
    cd.K = 7
    with open(out, "a", encoding="utf8") as h:
        so.finish_quad(d, m, p, v0, 7, "old stored point, drawn W", h, {"variant": "D0", "wdraw": "A0", "start": "stored"})


def find(points, tag):
    rows = [r for r in map(json.loads, open(points, encoding="utf8")) if r.get("solved") and tag in r["tag"]]
    r = next((z for z in rows[::-1] if z["tag"] == tag), rows[-1])
    return r, np.array([complex(*z) for z in r["v"]])


def descend(path, points, tag, seconds, out, nseeds=12):
    """chosen_551d_descent.descend with W_R: the setup of that module is replaced by `build` for the variant and draw of the point."""
    r, v = find(points, tag)
    k = r["degree"]
    old_setup, old_load = cs.setup, cd.load
    def setup(path, seed, high, kk):
        d, m, p = build(path, r["variant"], r["wdraw"], kk)
        clean(m, v)
        return d, m, p

    old_cert = cd.certify
    cs.setup = setup
    cd.load = lambda points, tag: (r | {"seed": 0, "high": 0}, v)
    cd.certify = lambda d, m, p, x, tag, h, extra: finish(d, m, p, x, cd.K, tag, h, extra)
    try:
        cd.descend(path, points, tag, seconds, out, k, nseeds)
    finally:
        cs.setup, cd.load, cd.certify = old_setup, old_load, old_cert
    rows = [json.loads(z) for z in open(out, encoding="utf8")]
    last = max(i for i, z in enumerate(rows) if z.get("solved") is not None and "joint descent" in z["tag"])
    rows[last] |= {"variant": r["variant"], "wdraw": r["wdraw"], "start": r["start"]}
    with open(out, "w", encoding="utf8") as h:
        for z in rows:
            cd.write(h, z)


def climb(path, points, tag, out, ktop=10):
    r, x = find(points, tag)
    v7 = x.copy()
    rng = np.random.default_rng(5)
    with open(out, "a", encoding="utf8") as h:
        for k in range(r["degree"] + 1, int(ktop) + 1):
            d, m, p = build(path, r["variant"], r["wdraw"], k)
            clean(m, x)
            cd.K = k
            keys = [str(a) for a in d["keys"]]
            xs = np.asarray(m.x)
            single = [(keys[i], cl.mono(keys, xs[t])) for i, t in cd.singles(xs[xs.sum(1) <= k], x != 0)]
            print(f"degree {k}: single-term equations on the support of the start: {single}", flush=True)
            x0 = x
            x, e, gone, put, left = cs.zero(m, x, k, rng, log=print)
            name = f"{r['tag']} | climbed to degree {k}"
            extra = {"variant": r["variant"], "wdraw": r["wdraw"], "start": r["start"], "single-term equations on the support of the start": single, "switched off by the solver": [keys[i] for i in gone],
                     "switched on by the solver": [keys[i] for i in put], "moved from the degree-7 zero": float(np.abs(np.abs(x) - np.abs(v7)).max()), "moved from the previous degree": float(np.abs(np.abs(x) - np.abs(x0)).max())}
            print(name, f"misfit {e:.1e} on {(x != 0).sum()} moved {extra['moved from the degree-7 zero']:.3f} off {extra['switched off by the solver']} on {extra['switched on by the solver']} left {left[:6]}", flush=True)
            if not (e < 1e-8 and np.abs(x).max() < 0.6):
                cd.write(h, {"tag": name, "degree": k, "solved": False, "misfit": e, "left": [[keys[i], z] for i, z in left], "on": int((x != 0).sum()), **extra})
                break
            m.xi = np.asarray(d["xi"], float).copy()
            rec = finish(d, m, p, x, k, name, h, extra)
            if not rec["solved"]:
                break
            x = np.array([complex(*z) for z in rec["v"]])
            c = cd.cost(d, p, x)
            cd.write(h, {"tag": name + " | cost", "cost": c[0], "parts": c[1], "brief": cd.brief(c[2])})
            print("    cost", round(c[0], 2), c[1], json.dumps(cd.brief(c[2])), flush=True)


def carry(path, points, tag, out, variants, wdraws=""):
    """A certified zero followed to other variants of the degree-5 coefficients (same draw) or to other draws (same variant): Newton from the point, same support."""
    r, v = find(points, tag)
    k = r["degree"]
    rng = np.random.default_rng(9)
    todo = [(a, r["wdraw"]) for a in variants.split(",") if a] + [(r["variant"], b) for b in wdraws.split(",") if b]
    with open(out, "a", encoding="utf8") as h:
        for variant, wdraw in todo:
            d, m, p = build(path, variant, wdraw, k)
            clean(m, v)
            cd.K = k
            keys = [str(a) for a in d["keys"]]
            x, e, gone, put, left = cs.zero(m, v, k, rng)
            name = f"real {variant} {wdraw} degree {k} | carried from {r['tag']}"
            extra = {"variant": variant, "wdraw": wdraw, "start": f"carried from {r['tag']}", "switched off by the solver": [keys[i] for i in gone], "switched on by the solver": [keys[i] for i in put],
                     "moved from the start": float(np.abs(np.abs(x) - np.abs(v)).max())}
            print(name, f"misfit {e:.1e} on {(x != 0).sum()} moved {extra['moved from the start']:.4f} off {extra['switched off by the solver']} on {extra['switched on by the solver']} left {left[:6]}", flush=True)
            if not (e < 1e-8 and np.abs(x).max() < 0.6):
                cd.write(h, {"tag": name, "degree": k, "solved": False, "misfit": e, "on": int((x != 0).sum()), **extra})
                continue
            rec = finish(d, m, p, x, k, name, h, extra)
            if rec["solved"]:
                c = cd.cost(d, p, np.array([complex(*a) for a in rec["v"]]))
                cd.write(h, {"tag": name + " | cost", "cost": c[0], "parts": c[1], "brief": cd.brief(c[2])})
                print("    cost", round(c[0], 2), c[1], json.dumps(cd.brief(c[2])), flush=True)


def support(path, points, tag, out, wdraws, tries=8, variant=None, k=None, off=""):
    """Zeros of other draws of W (or of a higher degree K, or with the fields OFF = "name;name" switched off) on exactly the support of a certified zero:
    D-flat points near its |v|^2 with the phases of the point (first two tries) or random phases, then chosen_551d_descent.settle (the support is held)."""
    r, v = find(points, tag)
    k = int(k) if k else r["degree"]
    variant = variant if variant and variant != "-" else r["variant"]
    with open(out, "a", encoding="utf8") as h:
        for wdraw in wdraws.split(","):
            wdraw = r["wdraw"] if wdraw == "-" else wdraw
            d, m, p = build(path, variant, wdraw, k)
            keys = [str(a) for a in d["keys"]]
            v = v.copy()
            for f in [a for a in off.split(";") if a]:
                v[keys.index(f)] = 0
            ids = np.flatnonzero(v)
            clean(m, v)
            cd.K = k
            so.lm(m, v, k, steps=0)
            xs = np.asarray(m.x)
            single = [(keys[i], cl.mono(keys, xs[t])) for i, t in cd.singles(xs[xs.sum(1) <= k], v != 0)]
            rng, hits, best = np.random.default_rng(int(wdraw[1:]) + 17 + k), 0, None
            for n in range(int(tries)):
                y = aw.bw.flat_point(m.Q[ids], m.xi, np.abs(v[ids]) ** 2 * np.exp((0.0 if n == 0 else 0.3) * rng.normal(size=len(ids))))
                if y is None:   # the D-flat generator fails when a U(1) is unbroken on the support: start from the |v|^2 of the point itself (try 0) or shaken by 10 %
                    y = np.abs(v[ids]) ** 2 * np.exp((0.0 if n == 0 else 0.1) * rng.normal(size=len(ids)))
                if y.max() > 0.3:
                    continue
                w = np.zeros(m.n, complex)
                w[ids] = np.sqrt(y) * (np.exp(1j * np.angle(v[ids])) if n < 2 else np.exp(2j * np.pi * rng.random(len(ids))))
                z, e, V = cd.settle(m, w, k)
                same = bool(((z != 0) == (v != 0)).all())
                print(f"support {variant} {wdraw} degree {k} off [{off}] try {n}: misfit {e:.1e} on {(z != 0).sum()} same support {same} largest vev {np.abs(z).max():.2f}", flush=True)
                if e < 1e-9 and np.abs(z).max() < 0.6:
                    hits += 1
                    c = cd.cost(d, p, z, cd.SEEDS[:6])
                    if best is None or (not same, c[0]) < best[0]:
                        best = ((not same, c[0]), z, n)
            name = f"real {variant} {wdraw} degree {k} | support of {r['tag']}" + (f" without {off}" if off else "")
            extra = {"variant": variant, "wdraw": wdraw, "start": f"support of {r['tag']}" + (f" without {off}" if off else ""), "tries": int(tries), "zeros found": hits, "single-term equations on the support": single}
            if best is None:
                cd.write(h, {"tag": name, "degree": k, "solved": False, **extra})
                print(name, "no zero in", tries, "tries; single-term equations:", single, flush=True)
                continue
            m.xi = np.asarray(d["xi"], float).copy()
            rec = finish(d, m, p, best[1], k, name, h, extra | {"same support": not best[0][0], "fields that went off": [keys[i] for i in np.flatnonzero((v != 0) & (best[1] == 0))], "moved from the reference zero": float(np.abs(np.abs(best[1]) - np.abs(v)).max())})
            if rec["solved"]:
                c = cd.cost(d, p, np.array([complex(*a) for a in rec["v"]]))
                cd.write(h, {"tag": name + " | cost", "cost": c[0], "parts": c[1], "brief": cd.brief(c[2])})
                print("    zeros", hits, "of", tries, "| cost", round(c[0], 2), c[1], json.dumps(cd.brief(c[2])), flush=True)

if __name__ == "__main__":
    {"seven": seven, "old": old, "descend": descend, "climb": climb, "carry": carry, "support": support}[sys.argv[1]](*sys.argv[2:])
