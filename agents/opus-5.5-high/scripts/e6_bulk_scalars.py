"""Masses of the 5D (bulk) scalars from the Fayet-Iliopoulos term in P, P2 and P3.

The two ends of the segment keep different supersymmetries. A bulk hypermultiplet scalar h that is
chiral for the first is antichiral for the second, so the D-terms are
  V = 1/2 |r_0 + r_1|^2 + r_h.(r_0 - r_1) + 1/2 |r_h|^2 ,   r_e = T_e + sum_e w q ,
in the units of e6_valley_p_masses, with r_h = sum of q w over the bulk chiral fields named as at
the first end. Then m_h^2 = q_h.(r_0 - r_1) + (one-loop part of order m_3/2^2). The first term does
not vanish when the condensate cancels r_0 + r_1. T_0 = T(h_1)/2 and T_1 = -T(h_2)/2 with h_1, h_2
the two supersymmetric parents; `traces` checks it, and with it the sign.
A hypermultiplet with charge x != 0 under the torus has scalars q and -q, and mass |x.t| (+ phase):
if it is light one of the two is tachyonic whenever q.(r_0 - r_1) != 0.

    python e6_bulk_scalars.py DIR traces              parents, generic point and valley
    python e6_bulk_scalars.py DIR valley TAG          masses next to the condensate, at the valley
"""

import json
import math
import sys
from collections import Counter
from pathlib import Path

import e6_fi_readings as fr
import e6_fi_search as fs
import e6_fi_sign as fsg
import e6_joint_valley as jv
import e6_model_p as mp
import e6_model_p_energy as en
import e6_models_p23 as p23
import e6_parent_first as pf
import e6_valley_p_masses as vm
import e6_valley_p_quartic as vq
import numpy as np
import sympy as sp

OUT = Path(__file__).resolve().parents[1] / "data" / "e6_bulk_scalars.json"
UNIT = vm.UNIT
PAIRS = {"P": (4, 31, 0), "P2": (4, 6, 0), "P3": (4, 3, 35)}


def save(**new):
    old = json.loads(OUT.read_text()) if OUT.exists() else {}
    OUT.write_text(json.dumps(old | new, indent=1) + "\n")


def chirals(s):
    """Massless bulk scalars of hypermultiplets, chiral for the supersymmetry of the first end."""
    return [b for b in s.S if b["a"] % 2 == 0 and abs(b["L"][22]) < 1e-9
            and b["L"][20:].sum() < 0]


def local(s, flip=1):
    """(T_0, T_1). flip = -1: the wrong sign for the bulk scalars, as a control."""
    z = flip * sum(b["q"] * b["n"] for b in chirals(s))
    f = sum(b["q"] * b["n"] for b in s.F if b["a"] % 2 == 0)
    end = [sum(s.S[i]["q"] * s.S[i]["n"] for i in e) for e in vm.ends(s)]
    return (end[0] + (z + f) / 2, end[1] + (f - z) / 2)


def traces(folder):
    st = pf.Starts(folder)
    spec = fsg.spectra(st)[0, 165]
    par = st.parent(0, 165)
    gp, tr, out = np.linalg.inv(par.g), [fsg.trace(z) for _, z in spec], {}
    for tag, (_, j, k) in PAIRS.items():
        c, w = p23.get(folder, tag)
        a, b = tr[j] / 2, -tr[k] / 2
        row = {"parents": [round(float(x @ gp @ y), 3) for x, y in ((a, a), (b, b), (a, b))]}
        for point in ("zero", "valley"):
            s = fs.light_states(c, c.model(w[point]))
            for flip in (1, -1):
                a, b = local(s, flip)
                assert np.allclose(a + b, s.trace)
                row[point, flip] = [round(float(x @ s.gi @ y), 3) for x, y in
                                    ((a, a), (b, b), (a, b))]
            a, b = local(s)
            rows = Counter()
            for x in chirals(s):
                rows[fs.name(x), *(round(float(x["q"] @ s.gi @ d), 2) + 0. for d in
                                   (a - b, -2 * b, 2 * a))] += x["n"]
            out.setdefault(tag, {})[point] = [[*k, n] for k, n in sorted(
                rows.items(), key=lambda z: z[0][1])]
        assert row["zero", 1] == row["valley", 1] == row["parents"] != row["zero", -1]
        out[tag]["norms T_0, T_1, T_0.T_1"] = row["parents"]
        print(tag, row)
        for point in ("zero", "valley"):
            print("  ", point, "[name, q.(T_0 - T_1), with -Tr q at end 0, at end 1, number]")
            for z in out[tag][point]:
                print("     ", z, flush=True)
    save(traces=out)


def casimir(q, gi, roots):
    return float(q @ gi @ q + .5 * sum(max(0., -2 * float(q @ gi @ r)) for r in roots))


def valley(folder, tag, m=.3162):
    """Bulk masses in the condensate of the brane fields; the one-loop part keeps the massless
    vectors only: 7 zeta(3) C m^2/(4 pi^4) g^2, as for a brane scalar (derivation in the report)."""
    j = jv.Joint(folder, tag)
    s, gi, x = j.x.s, j.x.s.gi, j.x
    a, b = local(s)
    out = {}
    for m_ in (m, .39):
        con, (v, f, _, _) = j.condensate(j.t0, j.a0, m_)
        w = f * f
        e0 = np.array([i in x.terms[0] for i in x.id])
        d = a - b + (w * np.where(e0, 1, -1)) @ con.q
        unit = 4 * vm.UNIT * vm.loop(0, 0, m_)
        rows = Counter()
        for y in chirals(s):
            fi, so = float(y["q"] @ gi @ d), unit * casimir(y["q"], gi, j.roots)
            rows[fs.name(y), round(fi, 2), round(so, 2), round(fi + so, 2)] += y["n"]
        out[str(m_)] = [[*k, n] for k, n in sorted(rows.items(), key=lambda z: z[0][3])]
        print(tag, "m", m_, "[name, FI part, one-loop part, sum, number]")
        for z in out[str(m_)][:8]:
            print("    ", z)
    save(**{tag + " valley": out})


def quartic(j):
    """V = 1/2 w.A w + lin.w over all brane and bulk scalars at the valley, with w >= 0. The
    F-terms |phi phi'|^2, |phi h|^2 of the brane Yukawas with a massless bulk field are all added
    with a positive sign and full size, so they can only make V too high."""
    x, s, chi = j.x, j.x.s, chirals(j.x.s)
    a, b = local(s)
    brane = [(s.S[i], e, i) for e in (0, 1) for i in x.terms[e]]
    n0 = len(brane)
    field = [z[0] for z in brane] + chi
    q = np.array([z["q"] for z in field])
    end = np.array([z[1] for z in brane] + [2] * len(chi))
    s0, s1, sb = ((end == k).astype(float) for k in range(3))
    m = (q @ s.gi @ q.T) * (np.outer(s0 + s1, s0 + s1) + np.outer(sb, s0 - s1)
                            + np.outer(s0 - s1, sb) + np.outer(sb, sb))
    fi = np.where(end == 2, q @ s.gi @ (a - b), q @ s.gi @ (a + b))
    at, by = {z[2]: n for n, z in enumerate(brane)}, {}
    for k, z in enumerate(chi):
        by.setdefault(vm.key(z["q"]), []).append(n0 + k)
    for e in (0, 1):
        for i, c in x.terms[e].items():
            for k, x2, v, h, _, p, n in c:
                y, ph = np.dot(v, j.t0), (np.dot(v, j.a0) + h + 1) % 2 - 1
                if p is None or abs(y) > .02 or abs(ph) > .03:
                    continue
                w = 2 * k * 4.**-(x2 + y * y / 2)
                tot = (s.S[i]["q"] + s.S[n]["q"]) * (-1, 1)[e]
                for g in by.get(vm.key(tot), ()):
                    m[at[i], at[n]] += w / len(by[vm.key(tot)])
                    m[at[i], g] += 2 * w / len(by[vm.key(tot)])
                    m[g, at[i]] += 2 * w / len(by[vm.key(tot)])
    return field, end, m, fi, n0


def flow(folder, tag, m=.3162, top=1e4):
    """Neutral scalars only, dw/dtau = -w dV/dw, from the condensate of the brane fields."""
    j = jv.Joint(folder, tag)
    field, end, a, fi, n0 = quartic(j)
    lin = fi.copy()
    lin[:n0] += jv.soft(j.x, j.t0, j.a0, m)
    lin[n0:] += [4 * vm.UNIT * vm.loop(0, 0, m) * casimir(z["q"], j.x.s.gi, j.roots)
                 for z in field[n0:]]
    _, (_, f, _, _) = j.condensate(j.t0, j.a0, m)
    nm = np.array([fs.name(z) for z in field])
    on, w = nm == "N", np.zeros(len(nm))
    w[:n0] = f * f
    w, rows = np.where(on, np.maximum(w, 1e-3), 0), []
    for k in range(6001):
        m2 = a @ w + lin
        if k % 1000 == 0 or w.max() > top:
            rows.append({"V": round(float(w @ a @ w / 2 + lin @ w), 1), "largest": [
                [("end 0", "end 1", "bulk")[end[i]], round(float(w[i]), 1)]
                for i in np.argsort(-w)[:6] if w[i] > .05], "lowest charged": {
                    str(z): round(float(m2[nm == z].min()), 1) for z in sorted(set(nm))
                    if z != "N" and m2[nm == z].min() < 0}})
            print("  ", tag, json.dumps(rows[-1]), flush=True)
            if w.max() > top:
                break
        w = np.where(on, np.maximum(w * np.exp(-m2 * min(.02, .2 / abs(m2[on]).max())), 1e-6), 0)
    save(**{tag + " flow": rows})


def hypers(c, e, w):
    """[(6 q, x, j)] of the 5D hypermultiplets with x != 0 next to the plane w."""
    st, keep = fs.light_states(c, c.model(w)), (mp.get, mp.model)
    mp.get, mp.model = (lambda _: (c, {"here": w})), (lambda _: st)
    vq.Exchange.short = fs.short
    try:
        jv.frame(c, e)
        x = jv.Coupled.__new__(jv.Coupled)
        x.sources = x.couplings = lambda *_: None
        vm.Soft.__init__(x, None, "here")
    finally:
        mp.get, mp.model = keep
    out = [(q, z[0], z[1]) for q, r in x.u.items() for z in r
           if abs(z[4] - 1 / 3) < .01 or abs(z[4] - 2 / 3) < .01]
    out += [(q, z[0], z[1]) for q, r in x.t.items() for z in r]
    return [z for z in out if any(z[1])], st


def test(c, e, w, t, al, m, g2=.5):
    """Hypermultiplets with x != 0: mass^2 in the units of the report, for both signs and with the
    condensate at either end: the lowest M^2 + one-loop part - |q.(r_0 - r_1)|."""
    hy, st = hypers(c, e, w)
    a, b = local(st)
    names, big, unit = {}, UNIT / g2, 4 * vm.UNIT * vm.loop(0, 0, m)
    ca, cb, cw = (np.array(z) for z in c.sm[1:])
    f, gi = np.array(c.sm[0]), st.gi
    for q, x, j in hy:
        q = np.array(q) / 6
        ph = (np.dot(x, al) + j + 1) % 2 - 1
        mass2 = float(np.dot(x, t)**2 + (ph * m)**2)
        y = round(6 * (q @ f) - 2 * (q @ ca + 2 * (q @ cb)) - 3 * (q @ cw))
        kind = ("coloured" if abs(q @ ca) + abs(q @ cb) > .1 else "weak or Y"
                if abs(q @ cw) > .1 or y else "neutral")
        for where, d in (("no condensate", a - b), ("end 0", -2 * b), ("end 1", 2 * a)):
            v = mass2 * big + unit * float(q @ gi @ q) - abs(float(q @ gi @ d))
            k = where, kind
            if k not in names or v < names[k][0]:
                names[k] = round(v, 2), round(math.sqrt(mass2), 3), round(abs(float(
                    q @ gi @ d)), 2)
    return names


def scan(folder, tag, count, seed=2, m=.3162):
    c, w = p23.get(folder, tag)
    keep, mp.get = mp.get, lambda _: (c, w)
    e = en.Energy(Path(folder) / p23.TAGS.get(tag, tag))
    mp.get = keep
    y2, seen, bad, out = m * m / 2, set(), Counter(), []
    todo = [z for z in fs.starts_at(e, y2, 4 * count, seed) if z[1] > .4]
    rng = np.random.default_rng(seed)
    for k in rng.permutation(len(todo))[:count]:
        p, done = fs.lowest(e, todo[k][2], y2, 90)
        t, n, al = e.split(p)
        t = t / math.sqrt(-n)
        v = e.V(t, al, y2, .4, False)
        if not done:
            bad["runaway or too slow"] += 1
            print("  start", k, "runaway or too slow, V", f"{v:.3e}", flush=True)
            continue
        if round(1e7 * v) in seen:
            bad["again"] += 1
            continue
        seen.add(round(1e7 * v))
        hs, grad = e.hessian(t, al, y2), abs(e.full(t, al, y2)).max()
        pl = fs.plane(c, e, t, al, sp.Rational(1, 20))[0]
        row = {"V": v, "gradient": float(grad), "Hessian/1e-4": (1e4 * hs[:4]).round(2).tolist(),
               "roots by simple factor": sorted(len(z) for z in fr.factors(
                   fr.gauge_roots(c, c.model(pl)), c.gi)),
               "hypers [lowest mass^2, M, |FI|]": {f"{a}, {b}": z for (a, b), z in sorted(
                   test(c, e, pl, t, al, m).items())}}
        out.append(row)
        print("  ", json.dumps(row), flush=True)
    print(tag, "valleys or saddles", len(out), dict(bad))
    save(**{tag + " scan": out})


if __name__ == "__main__":
    folder, what, *rest = sys.argv[1:]
    if what == "traces":
        traces(folder)
    if what == "valley":
        valley(folder, rest[0])
    if what == "flow":
        flow(folder, rest[0])
    if what == "scan":
        scan(folder, rest[0], *map(int, rest[1:]))
