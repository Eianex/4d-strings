# ruff: noqa: E501
"""551D40AD725A, character 39 (task 551d-rsym): a D-flat point on a support where F vanishes identically to the degree of the table, ready for real_551d_mp.

point X.pkl SUPPORTS.json INDEX POINTS.jsonl [TOP] [SEED]
    SUPPORTS.json: output of rsym_551d_milp.py; INDEX: which of its supports. The point: the D-flat point of the support with the largest least |v|^2 under
    |v|^2 <= TOP (default 0.36; linear program in doubles, then an exact rational solution of K s = -tau, |v_i|^2 = s_i / 48 pi^2), phases drawn with SEED
    (default 7; the moduli and phases are CHOSEN numbers: the support has no F equation to fix them up to the degree of the table).
    Writes one line in the format that real_551d.find reads (degree 10, variant Z0, draw A0), then
        python real_551d_mp.py cert X.pkl POINTS.jsonl TAG CERT.json.gz ; python real_551d_mp.py checks X.pkl CERT.json.gz TAG OUT.json 20 200
facts X.pkl SUPPORTS.json INDEX OUT.json
    without any draw: every table monomial of W has off-degree >= 2 (recounted, by degree, with the least off-degree); flat directions; the pair blocks
    (matching bound and generic rank by number of vevs); the least degree of a term allowed by G, S, H, P with off-degree <= 1 (integer programs, exponents <= 40)
    and whether the complete rules (N and I too, a2cubed_51_check_rules.Content.allowed with RULE_I=exact) allow it.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE COMMAND ...
"""

import json
import sys

import mpmath as mp
import numpy as np
import rsym_551d as rs
import structure_551d as st

mp.mp.dps = 80


def pick(path, supports, index):
    lb = rs.Labels(path)
    f = json.load(open(supports))["found"][int(index)]
    return lb, lb.mask(f["on"]), f


def point(path, supports, index, out, top=0.36, seed=7):
    lb, on, f = pick(path, supports, index)
    dt = rs.Dterms(lb)
    ok, least, s = dt.cone(on, float(top))
    assert ok, "no D-flat point with every field on under the bound"
    rat = dt.rational(on, s)
    assert rat is not None, "no exact rational point near the solution of the linear program"
    rng = np.random.default_rng(int(seed))
    kap = 1 / (48 * mp.pi**2)
    v, txt = np.zeros(lb.n, complex), {}
    for k, fr in rat.items():
        ph = 2 * mp.pi * mp.mpf(float(rng.random()))
        z = mp.sqrt(mp.mpf(fr.numerator) / fr.denominator * kap) * mp.expj(ph)
        v[lb.keys.index(k)] = complex(z)
        txt[k] = [mp.nstr(mp.re(z), 70), mp.nstr(mp.im(z), 70)]
    tag = f"table-strong support {index} of {supports.split('/')[-1]}, D-flat point with the largest least vev, phases seed {seed}"
    rec = {"tag": tag, "degree": 10, "variant": "Z0", "wdraw": "A0", "solved": True, "start": "no F equation: every W monomial of the table has two or more fields off", "on": int(on.sum()), "fields on": [lb.keys[i] for i in np.flatnonzero(on)],
           "exact |v|^2 in units of 1/(48 pi^2)": {k: f"{z.numerator}/{z.denominator}" for k, z in rat.items()}, "v in 70 digits": txt, "least and largest |v|": [float(np.abs(v[on]).min()), float(np.abs(v[on]).max())],
           "v": [[z.real, z.imag] for z in v.tolist()]}
    with open(out, "a", encoding="utf8") as h:
        h.write(json.dumps(rec) + "\n")
    print(tag, "| fields", int(on.sum()), "least and largest |v|", rec["least and largest |v|"], flush=True)


def facts(path, supports, index, out):
    import os

    os.environ.setdefault("RULE_I", "exact")
    lb, on, f = pick(path, supports, index)
    dt = rs.Dterms(lb)
    x, keys = lb.x, lb.keys
    offdeg = x[:, ~on].sum(1)
    deg = x.sum(1)
    res = {"support": f["on"], "fields on": int(on.sum()), "W monomials of the table by degree 3..10: [number, least total degree in off fields]": {int(k): [int((deg == k).sum()), int(offdeg[deg == k].min())] for k in range(3, 11)},
           "least off-degree over the whole table (must be >= 2)": int(offdeg.min()), "strong by the lattice": lb.strong(on)}
    rank, nfree, by, _ = dt.unbroken(on)
    res |= {"U(1) rank": rank, "unbroken U(1) directions": nfree, "complex flat directions of the D-flat set of the support (fields on minus rank)": int(on.sum()) - rank,
            "hidden root: doublets with both components on": int(sum(on[a] and on[b] for a, b in zip(*np.nonzero(lb.d["ops"][0][0]), strict=True)))}
    ms = st.Masses(lb.d)
    res["pair blocks: matching bound by number of vevs 0..8, and generic rank at 8"] = {nm: [[ms.bound(nm, on, k) for k in range(9)], ms.rank(nm, on, 8)] for nm in ms.bl}
    print(json.dumps(res, indent=1), flush=True)
    piv = lb.lattice(on)
    targets = ([None] if rs.inside(piv, lb.w) else []) + [int(j) for j in np.flatnonzero(~on) if rs.inside(piv, lb.wl[j])]
    rows = []
    for j in targets:
        k_, x_ = lb.ru.solve([] if j is None else [lb.ids[j]], [], 1, on=on)
        if k_ is None:
            rows.append({"off field": None if j is None else keys[j], "least term (G, S, H, P; exponents <= 40)": None})
            continue
        e = x_.copy()
        if j is not None:
            e[j] += 1
        ids = tuple(sorted(int(lb.ids[i]) for i in np.flatnonzero(e) for _ in range(int(e[i]))))
        why = lb.c.allowed(ids, why=True)
        rows.append({"off field": None if j is None else keys[j], "degree": int(e.sum()), "least term (G, S, H, P; exponents <= 40)": st.mono(keys, e), "complete rules (G, S, H, P, N, I)": "allowed" if why == "" else f"removed by {why}"})
        print(rows[-1], flush=True)
    res["terms beyond the table with at most one field off, by F equation (None = the term with every field on)"] = rows
    dg = [r["degree"] for r in rows if r.get("degree")]
    res["least degree of such a term (G, S, H, P)"] = min(dg) if dg else None
    ok = [r["degree"] for r in rows if r.get("complete rules (G, S, H, P, N, I)") == "allowed"]
    res["least degree of such a term among the least ones that the complete rules allow"] = min(ok) if ok else None
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    a = sys.argv[1:]
    {"point": point, "facts": facts}[a[0]](*a[1:])
