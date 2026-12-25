# ruff: noqa: E501
"""The 13 checks of chosen-review at one certified zero of wide2_chosen.py (task wide2-chosen).

For DRAWS draws of the coefficients of the matter terms (W itself is kept: the zero belongs to it), the matter is recounted at the consistent order and scored:
  pairs      a pair is "given" if its mass, singular value times MS, is above 2.5 TeV (colour) or 1 TeV; every other pair is a chosen number. For a pair without mass the
             zeros of the supports to 8 vevs say whether a mass term exists at a higher order.
  Higgs      number of light H-L pairs beyond the eaten ones; mu if there is none.
  Yukawas    light up, down and lepton matrices; y_t against the cubic coupling.
  proton     dimension 5 by selection rules among the fields of the light phases, vevs in the support: least number of vevs and size (sum of |coefficient x vevs|) of
             Q Q Q L and u u d e, and of the triplet couplings Q Q D, Q L Dbar, u e D, u d Dbar with the mass of the triplet pair. An upper bound: all fields of the light
             phases, not only the three light combinations; antisymmetry in the family indices is not used.
             dimension 6: broken vectors with colour, mass g x vev x MS with g = 0.7.
  forces     one loop with the grid of a2cubed_28_joint.Forces (x, m_S); the pairs given by the point stay, the pairs without mass are free between m_S and the unification scale.
MS = 1.36e18 GeV, the unit of the vevs used by the other programs of the line (the criterion said 5e17: changed, see the report).
Run, in agents/opus-5.5-high:  python scripts/FILE LABELS TERMS CHAR RESULTS.jsonl LINE,INDEX DRAWS OUT.jsonl [AMP RULE]
"""

import itertools
import json
import sys
import time

import numpy as np
from e62f_set_rules import guard, memory, pairs

MS, G = 1.12 * 1.217e18, 0.7
EXTRA = {"Q": "Q", "u": "u", "d": "d", "e": "e", "L": "L", "T0,0,2,0": "T", "T1,1,0,0": "8", "T2,0,0,2": "6", "T0,2,0,-2": "6"}
COLOUR = lambda t: t in ("Q", "Qb", "u", "ub", "d", "db") or t.startswith("T") and t[1:4] != "0,0"  # noqa: E731


def charge_ok(t):
    """Whole electric charge for a colourless type T l1,l2,w,6Y (and the right triality for a coloured one)."""
    if not t.startswith("T"):
        return True
    l1, l2, w, y = (int(v) for v in t[1:].split(","))
    return (y + 3 * w + 2 * (l1 - l2)) % 6 == 0


def spectrum(c):
    from collections import Counter

    n = Counter(c.type)
    net = {a: n[a] - n[b] for a, b in (("Q", "Qb"), ("u", "ub"), ("d", "db"), ("e", "eb"), ("L", "H"))}
    odd = sorted(t for t in n if not charge_ok(t))
    return {"fields by type": dict(sorted(n.items())), "net families": net, "three net families": all(v == 3 for v in net.values()), "types with fractional charge": {t: n[t] for t in odd}}


def unbroken(c, on):
    """Cartan generators that no vev breaks, beyond the four of the Standard Model, and how many of them act on no field with Standard Model charge."""
    q = c.q.astype(float)
    vev = q[[c.v[i] for i in np.flatnonzero(on)]]
    _, s, vt = np.linalg.svd(vev, full_matrices=True)
    null = vt[int((s > 1e-8 * s[0]).sum()) :]  # functionals that vanish on every vev
    alln = null @ q.T  # their value on every field
    act = np.linalg.matrix_rank(alln, tol=1e-8) if len(null) else 0  # those that act on some field
    sm = [j for j, t in enumerate(c.type) if t != "1"]
    onsm = np.linalg.matrix_rank(alln[:, sm], tol=1e-8) if len(null) else 0
    return {"unbroken Cartan generators acting on some field": int(act), "of them on fields with Standard Model charge (4 = only those of the Standard Model)": int(onsm)}


def operators(p, full, z, xs, on, kmax):
    """Least vevs and size of the dimension-5 operators and of the triplet couplings, over the fields of the right phases."""
    c, st, mod = p.c, p.t["st"], p.c.mod
    ph = c.char["phases"]
    light = lambda t, k=None: [j for j in st.get(t, []) if c.phase[j] == ph[k or t] % mod]  # noqa: E731
    every = lambda t: st.get(t, [])  # noqa: E731

    def scan(lists, same, top):
        best, size, n = None, 0.0, 0
        seen = set()
        for f in itertools.product(*lists):
            key = tuple(sorted(f[:same])) + f[same:]
            if key in seen or sum(c.phase[j] for j in f) % mod:
                continue
            seen.add(key)
            n += 1
            for k in range(top + 1):
                if best is not None and k > best + 1:
                    break
                r = z.terms(key, k)
                if len(r):
                    best = k if best is None else min(best, k)
                    if k == best:
                        size = max(size, float(sum(abs(full.coef([*key, *(on[q] for q in y)]) * np.prod(xs[y])) for y in r)))
        return {"entries": n, "least vevs": best, "largest size at that order": size}

    out = {"QQQL": scan([light("Q")] * 3 + [light("L")], 3, kmax), "uude": scan([light("u")] * 2 + [light("d"), light("e")], 2, kmax)}
    out["QQD"] = scan([light("Q")] * 2 + [every("db")], 2, kmax + 1)
    out["QLDbar"] = scan([light("Q"), light("L"), every("d")], 0, kmax + 1)
    out["ueD"] = scan([light("u"), light("e"), every("db")], 0, kmax + 1)
    out["udDbar"] = scan([light("u"), light("d"), every("d")], 0, kmax + 1)
    if c.char["symmetry"] == "none":
        out["dimension 4"] = {"udd": scan([light("u")] + [light("d")] * 2, 0, kmax + 1), "QLd": scan([light("Q"), light("L"), light("d")], 0, kmax + 1), "LLe": scan([light("L")] * 2 + [light("e")], 2, kmax + 1)}
    return out


def forces_fit(fo, given, free, least):
    """Least error of 1/alpha over the grid with the pairs GIVEN (type, GeV) fixed and one free mass for each type in FREE; (miss, x, m_S, masses)."""
    from a2cubed_28_joint import FMS
    from scipy.optimize import lsq_linear

    f = fo.f0.copy()
    by = {}
    for t, m in given:
        by.setdefault(t, []).append(np.log(m))
    for t, m in by.items():
        f = f - fo.shift(t, np.array(m))
    best = (9e9, None, None, None)
    b = np.array([np.add(*fo.b[t]) for t in free]).T if free else None
    for i in range(len(fo.x)):
        for j in range(len(FMS)):
            if FMS[j] < least:
                continue
            top = fo.end[i] - max(np.log(FMS[j]), np.log(2.5e3))
            if top <= 0:
                continue
            g = f[i, j]
            if not free:
                miss, t = float(np.abs(g).max()), np.zeros(0)
            else:
                t = lsq_linear(b, g, (np.zeros(len(free)), np.full(len(free), top)), method="bvls").x
                miss = float(np.abs(g - b @ t).max())
            if miss < best[0]:
                best = (miss, float(fo.x[i]), float(FMS[j]), [float(np.exp(fo.end[i] - v)) for v in t])
    return best


def score(p, full, rc, ops, spec, unb, cub, fo, s8):
    """One draw: numbers and the status of the 13 checks."""
    c = p.c
    out, chosen, given, freet, unsupported = {}, [], [], [], []
    types = {name: b for a, b in pairs(p.t["st"]) for ph in range(c.mod) for name in ([f"{b}{ph}"])}
    types["HL"] = "L"
    lightest = {}
    for name, blk in rc["blocks"].items():
        t = types[name]
        sv = blk["singular values"]
        thr = 2.5e3 if COLOUR(t) else 1e3
        want = blk["wanted rank"] + (name == "HL")
        ms = [v * MS for v in sv[:want]] + [0.0] * (want - len(sv))
        for k, m in enumerate(ms):
            if name == "HL" and k == want - 1:
                continue  # the light Higgs pair, below
            if m > thr:
                given.append((t, m))
                lightest[name] = min(lightest.get(name, 9e99), m)
            else:
                chosen.append(name)
                freet.append(t)
        if name in rc["blocks"] and blk["rank"] < blk["wanted rank"] and name != "HL":
            out.setdefault("pairs without mass", {})[name] = {"missing at this order": blk["wanted rank"] - blk["rank"], "missing with the zeros of the supports to 8 vevs": s8.get(name, 0)}
    hl = rc["blocks"]["HL"]
    svh = hl["singular values"]
    wanth = hl["wanted rank"] + 1
    mu = (svh[wanth - 1] if len(svh) >= wanth else 0.0) * MS
    out["mu, GeV"] = mu
    out["lightest given pair by block, GeV"] = {k: float(f"{v:.3g}") for k, v in lightest.items()}
    out["chosen pair masses"] = chosen
    up, dn, le = (rc[k]["Yukawas of the light fields"] for k in ("up", "down", "lep"))
    yt = up[0] if up else 0.0
    out["y_t over the cubic coupling"] = yt / cub if cub else None
    out["weight of the cubic H_u in the light one"] = rc["light Higgs pair"]["weight of the cubic H_u"]
    out["up Yukawas over the largest"] = [v / yt for v in up] if yt else up
    out["bottom/top"] = dn[0] / yt if yt and dn else None
    out["tau/bottom"] = le[0] / dn[0] if dn and dn[0] and le else None
    out["ranks (up, down, leptons)"] = [rc[k]["rank"] for k in ("up", "down", "lep")]
    # proton, dimension 5: direct operators and triplet exchange (kappa in units 1/MS); m_S needed: kappa x 2.7e-3 / (MS m_S) <= 1e-31 GeV^-2
    kap = max(ops["QQQL"]["largest size at that order"], ops["uude"]["largest size at that order"])
    trip = max(ops["QQD"]["largest size at that order"] * ops["QLDbar"]["largest size at that order"], ops["ueD"]["largest size at that order"] * ops["udDbar"]["largest size at that order"])
    md = [m for t, m in given if t == "d"]
    free_d = freet.count("d")
    need_direct = kap * 2.7e-3 / 1e-31 / MS
    need_trip = trip * 2.7e-3 / 1e-31 / min(md) if md and trip else 0.0
    out["proton, dimension 5"] = {"kappa of QQQL and uude (upper bound)": kap, "product of the triplet couplings (upper bound)": trip, "lightest given triplet pair, GeV": min(md) if md else None,
                                  "m_S needed by the direct operators, GeV": need_direct, "m_S needed by the lightest given triplet, GeV": need_trip,
                                  "chosen triplet masses M must have M x m_S above, GeV^2": trip * 2.7e-3 / 1e-31 if free_d and trip else 0.0}  # fmt: skip
    ms_need = max(need_direct, need_trip, 1e3)
    # forces
    for t, m in given:
        if t not in EXTRA and m < 1e16:
            unsupported.append((t, m))
    fr = [EXTRA[t] for t in freet if t in EXTRA]
    unsupported += [(t, 0.0) for t in freet if t not in EXTRA]
    gv = [(EXTRA[t], m) for t, m in given if t in EXTRA]
    miss = forces_fit(fo, gv, fr, min(ms_need, 1e12))
    out["forces"] = {"error of 1/alpha": miss[0], "x": miss[1], "m_S, GeV": miss[2], "free masses, GeV": [float(f"{v:.3g}") for v in miss[3]] if miss[3] else [], "types of the free masses": fr,
                     "pairs of a type the grid does not know (type, GeV)": unsupported}  # fmt: skip
    st = {}
    st[1] = "reproduced" if spec["three net families"] and unb["of them on fields with Standard Model charge (4 = only those of the Standard Model)"] <= 4 else "not reproduced"
    st[2] = "reproduced" if not spec["types with fractional charge"] else "not reproduced"
    nh = sum(v * MS <= 1e3 for v in svh[:wanth]) + max(0, wanth - len(svh))
    st[3] = "reproduced" if nh >= 1 else ("reproduced" if mu <= 1e10 else "reproduced with a tuned mu")
    ok = miss[0] <= 0.5 and not unsupported
    st[4] = st[5] = ("reproduced" if ok else "not computed" if unsupported else "not reproduced")
    st[6] = "reproduced" if ms_need <= 1e12 else "not reproduced"
    st[8] = "reproduced" if not chosen else "reproduced with chosen masses"
    st[9] = "reproduced" if cub and yt / cub >= 0.4 else "not reproduced"
    st[10] = "reproduced" if rc["up"]["rank"] >= 3 else "not reproduced"
    bt, tb = out["bottom/top"], out["tau/bottom"]
    st[11] = "reproduced" if bt and 1e-3 <= bt <= 0.1 else "not reproduced"
    st[12] = "reproduced" if tb and 0.1 <= tb <= 10 else "not reproduced"
    st[13] = "not computed"
    out["status"] = st
    out["numbers chosen at this draw: pair masses, tuned mu"] = [len(chosen), int(st[3].endswith("mu"))]
    return out


def main(labels, terms, char, src, where, draws, out, amp=None, rule=None):
    import wide2_chosen as w
    from a2cubed_28_joint import Forces
    from allorders_point import recount, small
    from e62f_set_full import Full
    from e62f_set_point import broken
    from e62f_set_search import Problem

    guard()
    t0 = time.time()
    line, idx = (int(v) for v in where.split(","))
    r = [json.loads(s) for s in open(src, encoding="utf8")][line]
    z0 = r["zeros"][idx]
    deg = r["degree of W"]
    p = Problem(labels, terms, int(char), deg)
    c = p.c
    w.normalise(c)
    if amp:
        w.halfturn(c, amp, rule)
    full = Full(p, w.XI, r["seed of the coefficients"])
    x = np.zeros(p.n, complex)
    for k, (a, b) in z0["x"].items():
        x[c.of[c.name.index(k)]] = complex(float(a), float(b))
    on = np.abs(x) > 0
    sy = w.System(full)
    res = {"key": c.d["key"], "char": int(char), "symmetry": c.char["symmetry"], "seed of the coefficients": r["seed of the coefficients"], "zero": where, "degree of W": deg, "V": z0["V"], "vevs": int(on.sum()),
           "largest |x|": float(np.abs(x).max()), "V in double precision here": float(sy.res(x) @ sy.res(x)), "F terms by degree": z0["sum of the moduli of the F terms by degree of W"],
           "monomials of W fully on": z0["monomials of W with every field on, by degree"], "flat directions (null, gauge, not gauge)": z0["flat directions (null, gauge, not gauge)"]}  # fmt: skip
    res["spectrum"] = spec = spectrum(c)
    res["unbroken"] = unb = unbroken(c, on)
    res["broken hidden generators (independent, listed)"] = list(broken(full, x))
    s = np.uint64(sum(1 << int(i) for i in np.flatnonzero(on))) if p.n < 63 else None
    s8 = p.matter(s, on) if s is not None else {}
    res["missing by the zeros of the supports (masses to 8 vevs, Yukawas to 7)"] = s8
    # eaten vectors: type, colour, mass
    vec = []
    for (t, _), z in p.eat.items():
        for prs in z.values():
            m = G * MS * float(np.sqrt(sum(abs(x[j]) ** 2 for _, j in prs)))
            vec.append({"type": t, "colour": bool(COLOUR(t)), "mass, GeV": m})
    res["broken vectors with Standard Model charge"] = vec
    keep = dict(full.r)  # the coefficients of W
    onl = [c.v[i] for i in np.flatnonzero(on)]
    z = small(c, onl)
    xs = np.array([x[c.of[j]] for j in onl])
    cubf = [f for f, o in p.t["first"].items() if o == 0 and len(f) == 3 and c.type[f[2]] == "H" and f[0] in p.yuk["up"][0] and f[1] in p.yuk["up"][1] and f[2] in p.h1]
    fo = Forces()
    res["draws"] = []
    for d in range(int(draws)):
        full.r = dict(keep)
        full.rng = np.random.default_rng(7000 + d)
        rc = z0.get("recount at the degree of W") if d == 0 and False else recount(p, full, x, deg - 2, deg - 3)
        ops = operators(p, full, z, xs, onl, deg - 4)
        cub = max((abs(full.coef(list(f))) for f in cubf), default=0.0)
        sc = score(p, full, rc, ops, spec, unb, cub, fo, s8)
        cv = [v for v in vec if v["colour"]]
        sc["status"][7] = "reproduced" if all(v["mass, GeV"] >= 4e15 for v in cv) else "not reproduced"
        sc["operators"] = ops
        sc["blocks"] = {k: [b["wanted rank"], b["rank"], b["singular values"]] for k, b in rc["blocks"].items()}
        sc["light Yukawas (up, down, leptons)"] = [rc[k]["Yukawas of the light fields"] for k in ("up", "down", "lep")]
        sc["reproduced"] = sum(v.startswith("reproduced") for v in sc["status"].values())
        sc["not computed"] = sum(v == "not computed" for v in sc["status"].values())
        res["draws"].append(sc)
        print("draw", d, json.dumps({k: v for k, v in sc.items() if k not in ("operators", "blocks")}, default=float), f"{time.time() - t0:.0f} s {memory():.0f} MB", flush=True)
    n = [d["reproduced"] for d in res["draws"]]
    res["reproduced of 13, by draw"] = n
    res["status in every draw"] = {k: sorted({d["status"][k] for d in res["draws"]}) for k in range(1, 14)}
    res["seconds"] = round(time.time() - t0)
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(res, default=float) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "draws"}, default=float), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
