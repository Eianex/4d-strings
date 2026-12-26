# ruff: noqa: E501
"""Exact quartic coefficients of W for B565D9970A05 with the programs of higher-couplings (task b565-top-rule).

`fields`: the model from data/a2cubed_wide.json in the format of `higher_couplings_run.py fields`, with the numbers of data/a2cubed_B565D9970A05_fields.json added;
`quartic`: as quartics() of higher_couplings_run.py. Four fields have a left oscillator (the zero weights of the octet 15 and of the weak triplet 17, and the singlet 20), which
that program does not know: their quartic terms are left out (null), and so are the gauge equations that contain them. Their cubic terms: C = 2 (o . n) 2^(-o^2), n the unit
vector of the oscillator (for the singlet: orthogonal to the N-odd parts of the colour and weak roots); the same formula is compared with the charged components by gauge symmetry.
`compare`: cubic moduli and list of quartic terms against a2cubed_51_check_rules.py (the rules of the vacuum programs).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE fields OUT.pkl | python FILE quartic OUT.pkl QUARTIC.json | python FILE compare OUT.pkl QUARTIC.json
"""

import json
import pickle
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

KEY = "B565D9970A05"
DATA = Path(__file__).resolve().parents[1] / "data"


def fields(out):
    import a2cubed_check_models as cm
    import a2cubed_lattices as al
    import a2cubed_rules as ru
    import a2cubed_wide_filters as wf
    from a2cubed_check_left import Left
    from higher_couplings_run import allowed

    d = json.loads((DATA / "a2cubed_wide.json").read_text(encoding="utf8"))
    e = next(x for x in d["models"] if x["key"] == KEY)
    b = list(al.cases().values())[int(e["case"])]
    lat = Left(b.kinds, b.code.tolist(), b.perm, b.sign)
    s = wf.Study(lat, {"h": e["432 h"], "s": e["432 s"], "frame": e["432 frame a, b, w, F"]}, *e["engine (order of planes, torsion)"], cm.glue_vectors(lat))
    fl = ru.Fields(KEY, s.mod, s.fr)
    m = fl.m
    rows = [(f.n, np.array(f.charge), np.array(f.odd), f.pr, f.ro, f.r, f.lab) for f in fl.f]
    pool = defaultdict(list)
    key = lambda n, q, o, pr, ro, r: (tuple(n), tuple(q), tuple(o), tuple(map(int, pr)), tuple(map(int, ro)), tuple(map(int, r)))  # noqa: E731
    for i, x in enumerate(json.loads((DATA / f"a2cubed_{KEY}_fields.json").read_text())["fields"]):
        pool[key(x["n"], x["charge"], x["odd"], x["pr"], x["ro"], x["r"])].append(i)
    num = [pool[key(f.n, f.charge, f.odd, f.pr, f.ro, f.r)].pop(0) for f in fl.f]
    assert not any(pool.values())
    vec = [(pl, pr) for g, pl, pr, r, lv, w in ru.states(m, 1.0) if lv == 0]
    terms = {3: ru.cubic(fl), 4: allowed(fl, 4)}
    print("fields", len(rows), "twist states d", m.d, "left levels", Counter(f.lev for f in fl.f), "twisted", sum(f.n[0] % 2 for f in fl.f), {k: len(v) for k, v in terms.items()},
          "by twist fields", {k: dict(Counter(sum(fl.f[i].n[0] % 2 for i in t) for t in v)) for k, v in terms.items()}, "torsions", m.info["torsions"])
    with open(out, "wb") as h:
        pickle.dump({"f": rows, "gram": fl.lat.gram, "nu": fl.lat.nu, "gr": m.gr, "sig": m.sig, "s": fl.s, "vec": vec, "d": m.d, "terms": terms, "levels": sorted({f.lev for f in fl.f}), "number": num}, h)


def quartic(path, out):
    import time

    import higher_couplings_amplitude as h
    import higher_couplings_run as hr
    import mpmath as mp

    mp.mp.dps = 30
    with open(path, "rb") as f:
        d = pickle.load(f)
    g = np.array(d["gram"]) / 432**2
    lev = [1 - 0.25 - float(np.array(f[1]) @ g @ np.array(f[1])) / 2 if f[0][0] % 2 else 0.0 for f in d["f"]]     # 4 N-odd directions: h = 1/4
    osc = {i for i, x in enumerate(lev) if x > 0.4}
    assert len(osc) == 4
    keep = [i for i in range(len(d["f"])) if i not in osc]
    new = {i: k for k, i in enumerate(keep)}
    full = d["terms"]
    sub = {**d, "f": [d["f"][i] for i in keep], "terms": {n: [tuple(new[i] for i in t) for t in v if not osc & set(t)] for n, v in full.items()}}
    amp = h.Amplitude(sub)
    al = amp.al
    print("N-odd directions, left and right", al.nodd, "determinant", al.det, flush=True)
    t0 = time.time()
    c3 = {t: complex(amp.cubic(t)) for t in sub["terms"][3]}
    s = mp.mpf("1e-10")
    lam, spread = {}, 0.0
    for n, q in enumerate(sub["terms"][4]):
        tw, ev = [i for i in q if al.tw[i]], [i for i in q if not al.tw[i]]
        assert len(tw) in (0, 2)
        orders = [(*tw, *ev), (tw[1], tw[0], ev[1], ev[0])] if tw else [q, (q[1], q[2], q[3], q[0]), (q[3], q[1], q[0], q[2]), (q[2], q[0], q[1], q[3])]
        v = [complex(amp.quartic(o, s, y)[0]) for o in orders for y in (s * 7 / 10, -3 * s)]
        spread = max(spread, max(abs(x - v[0]) for x in v))
        lam[q] = v[0] / 2 / np.pi
        if n % 100 == 0:
            print(n, round(time.time() - t0), "s, spread", spread, flush=True)
    w = hr.Ward(amp, d["vec"])
    # gauge equations that need a coefficient of an oscillator state are skipped
    bos = [np.round(np.r_[np.array(d["f"][i][1]), 36 * np.array(d["f"][i][3])]).astype(int) for i in osc]
    keys = {tuple(b.tolist()) for b in bos}
    evs, seen = [], set()
    for pl, _ in d["vec"]:
        v = np.zeros(34)
        v[:22] = 432 * pl
        k = min(tuple(np.round(v)), tuple(np.round(v @ al.N)))
        if k not in seen:
            seen.add(k)
            evs.append(al.e(v))
    assert len(evs) == len(w.gen)

    def violation(coef):
        worst, checks, skipped = 0.0, 0, 0
        for r, e in zip(w.gen, evs, strict=True):
            lost = {i for i in amp.T if tuple(np.round((al.vec(i) + e)[:28]).astype(int).tolist()) in keys}
            up, tot = defaultdict(list), defaultdict(complex)
            for (j, i), z in r.items():
                up[j].append((i, z))
            for m, z in coef.items():
                for j in set(m):
                    for i, x in up[j]:
                        t = list(m)
                        t.remove(j)
                        t = tuple(sorted((*t, i)))
                        tot[t] += x * z * t.count(i)
            for t, z in tot.items():
                if lost & set(t):
                    skipped += 1
                else:
                    checks += 1
                    worst = max(worst, abs(z))
        return worst, checks, skipped

    print("seconds", round(time.time() - t0), "spread over pictures and positions", spread)
    print("generators", len(w.gen), "violation (value, equations, skipped): cubic", violation(c3), "quartic", violation(lam))
    first = next(t for t, z in lam.items() if abs(z) > 0.1 and any(j in t for r in w.gen for j, _ in r))
    print("control, one sign changed", violation({**lam, first: -lam[first]}))
    level = lambda z: None if abs(z) < 1e-5 else 6 * np.log2(abs(z) / hr.LAM)  # noqa: E731
    lv = {t: level(z) for t, z in lam.items()}
    print("(twist fields, n of Lambda 2^(n/6)): monomials", sorted(Counter((sum(al.tw[i] for i in t), None if x is None else round(x, 3)) for t, x in lv.items()).items(), key=str))
    print("sizes: min, quartiles, max", np.percentile([abs(z) for z in lam.values() if abs(z) > 1e-5], [0, 25, 50, 75, 100]).round(3), "zero", sum(x is None for x in lv.values()), "of", len(lv))
    back = lambda t: [int(d["number"][keep[i]]) for i in t]  # noqa: E731
    c = {tuple(back(t)): hr.phase(z) * abs(z) for t, z in c3.items()}
    # the oscillator states
    num = d["number"]
    met = np.zeros((28, 28))
    met[:22, :22], met[22:, 22:] = g, np.array(d["gr"]) / 144
    odd = [np.r_[np.array(f[2]), np.array(f[4])].astype(float) for f in d["f"]]
    note = {}
    a, b, wk = np.array(json.loads((DATA / f"a2cubed_{KEY}_fields.json").read_text())["sm roots a, b, w"], float)
    nu = np.array(d["nu"])

    def od(x):
        """N-odd part of the gauge boson whose N-even part is x."""
        return next(432 * (v - v @ nu) / 2 for v, _ in d["vec"] if np.abs(216 * (v + v @ nu) - x).max() < 1e-3)
    basis = np.array([od(x) for x in (a, b, wk)])
    u, sv, vt = np.linalg.svd((np.eye(22) - nu) / 2)
    space = vt[: int((sv > 1e-9).sum())]
    gr = space @ g @ space.T
    con = basis @ g @ space.T
    coef = np.linalg.svd(con)[2][-1]
    y = coef @ space
    y /= np.sqrt(coef @ gr @ coef)
    wk1 = od(wk) / np.sqrt(od(wk) @ g @ od(wk))
    for i in osc:
        lab = tuple(int(x) for x in d["f"][i][6])
        kind = tuple(json.loads((DATA / f"a2cubed_{KEY}_fields.json").read_text())["fields"][num[i]][k] for k in ("m", "h"))
        n = {15: None, 17: wk1, 20: y}[kind[0]]
        for t in full[3]:
            if i in t and n is not None:
                e = next(k for k in t if d["f"][k][0][0] % 2 == 0)
                o = odd[e]
                note[tuple(int(num[k]) for k in t)] = 2 * abs(o[:22] @ g @ n) * 2 ** -(o @ met @ o)
        print("oscillator state", kind, lab, sorted(Counter(round(z, 6) for t, z in note.items() if num[i] in t).items()))
    ch = Counter(round(abs(z), 6) for t, z in c.items() if any(json_m(k) == 17 for k in t))
    print("charged components of the weak triplet 17:", sorted(ch.items()), "(gauge symmetry: sqrt 2 times the zero weight)")
    Path(out).write_text(json.dumps({"note": "Quartic coefficients of W and gauge generators [charge of the root, [[to, from, re, im]]] of B565D9970A05 (higher_couplings), field numbers of a2cubed_B565D9970A05_fields.json: [fields, lambda], W4 = g_st^2 sqrt(alpha') sum lambda phi^4 / symmetry; terms with an oscillator state are in `unknown`. C3: [fields, value]; `C3 oscillator`: modulus only.",
        "Lambda": hr.LAM, "lambda": [[back(t), 0.0 if lv[t] is None else round(hr.phase(lam[t]) * abs(lam[t]), 8)] for t in sorted(lam)],
        "generators": [[(432 * (v[:22] + v[:22] @ nu) / 2).round().astype(int).tolist(), [[int(num[keep[j]]), int(num[keep[i]]), round(complex(z).real, 9), round(complex(z).imag, 9)] for (j, i), z in r.items()]] for v, r in zip(roots_of(d, al), w.gen, strict=True)],
        "unknown": [[int(num[i]) for i in t] for t in full[4] if osc & set(t)], "C3": [[list(t), round(z, 8)] for t, z in c.items()], "C3 oscillator": [[list(t), round(z, 8)] for t, z in note.items()]}, separators=(",", ":")) + "\n")


def roots_of(d, al):
    """The gauge bosons in the order of Ward.gen (one of each pair of images)."""
    out, seen = [], set()
    for pl, _ in d["vec"]:
        v = np.zeros(34)
        v[:22] = 432 * pl
        k = min(tuple(np.round(v)), tuple(np.round(v @ al.N)))
        if k not in seen:
            seen.add(k)
            out.append(np.asarray(pl))
    return out


def json_m(k, memo={}):  # noqa: B006
    if not memo:
        memo.update({i: x["m"] for i, x in enumerate(json.loads((DATA / f"a2cubed_{KEY}_fields.json").read_text())["fields"])})
    return memo[k]


def compare(path, quartic):
    import a2cubed_51_check_rules as ru
    import a2cubed_b8_walk as bw

    with open(path, "rb") as h:
        d = pickle.load(h)
    c, num = ru.Content(DATA / f"a2cubed_{KEY}_fields.json"), d["number"]
    q = json.loads(Path(quartic).read_text())
    size = bw.Size(c)
    c3 = [abs(z) - size(t) for t, z in q["C3"]]
    o3 = [(t, z, size(t)) for t, z in q["C3 oscillator"]]
    print("cubic terms", len(c3), "largest difference of the modulus", max(map(abs, c3)), "| oscillator states: (exact, used before)", dict(Counter((round(z, 4), round(x, 4)) for _, z, x in o3)))
    bad = [t for t in d["terms"][4] if not c.allowed([num[i] for i in t])]
    print("quartic terms", len(d["terms"][4]), "not allowed by the second rules", len(bad))
    kind = Counter()
    name = {i: c.name[k] for k, v in c.mult.items() for i in v}
    for t, n in q["lambda"]:
        kind[" ".join(sorted(name[i] for i in t)), n == 0] += 1
    print({k: (kind[k, False], kind[k, True]) for k in sorted({a for a, _ in kind})})


if __name__ == "__main__":
    {"fields": fields, "quartic": quartic, "compare": compare}[sys.argv[1]](*sys.argv[2:])
