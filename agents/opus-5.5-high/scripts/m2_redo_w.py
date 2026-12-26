# ruff: noqa: E501
"""W of 0D0A9B9832EE, character 41, with every exact zero (task m2-redo, section 1).

zeros LABELS TERMS FIELDS MAP OLD.json OUT.json    every monomial of degree 5 to 8: coefficient_rule_pictures.symmetric (zero or two twist fields), level sums (four);
                                                   a monomial with a combination field is zero only if every component is; the older zeros OLD.json must all be found again
table LABELS TERMS MAP ZEROS.json OUT.json         unknown coefficients = dimension of what the zeros leave of the hidden invariants of each product, by degree
Run in agents/opus-5.5-high: PYTHONPATH=../../src:scripts python scripts/FILE MODE ...
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict

import numpy as np


def setup(labels, terms, mapp, zeros=None):
    import real_w_map as rm
    import wide2_chosen as w
    from e62f_set_search import Problem

    p = Problem(labels, terms, 41, 8)
    w.normalise(p.c)
    return p, rm.Exact(p.c, mapp, zeros)


def monomials(p):
    return [tuple(int(p.c.v[i]) for i in np.repeat(np.arange(p.n), e)) for e in p.ex.astype(int)]


def zeros(labels, terms, fields, mapp, old, out):
    import coefficient_rule_pictures as cp
    import real_w as rw
    import twist_phase as tp
    import twist_phase_zeros as tz

    p, ex = setup(labels, terms, mapp)
    c = p.c
    amp, *_ = rw.load(fields)
    lev, memo, t0 = tz.Levels(tp.Form(amp), cut=10.0, most=60), {}, time.time()
    every = cp.All(amp)
    before = {tuple(sorted(m)) for m in json.load(open(old))["zero monomials"]}
    stat, res, lost = Counter(), [], []

    def one(k):
        if k not in memo:
            nt = sum(ex.tw[i] for i in k)
            if nt > 2:
                memo[k] = "level sums" if lev.zero(k)[0] else None
            elif every.zero(k):
                memo[k] = "no piece in some assignment"
            else:
                memo[k] = "symmetry" if cp.symmetric(amp, k) else None
        return memo[k]

    for f in monomials(p):
        if len(f) < 5:
            continue
        parts = ex.expand(f)
        got = [one(k) for k in parts]
        name = [c.name[j] for j in f]
        was = tuple(sorted(name)) in before
        why = None if None in got else "symmetry" if "symmetry" in got else got[0]
        nt = sum(ex.tw[i] for i in parts[0])
        if was and why is None:
            lost.append(name)
        stat[len(f), nt, "zero: " + why + (", known" if was else ", new") if why else "not seen"] += 1
        res.append((name, why, was))
        if len(res) % 50 == 0:
            print(len(res), f"{time.time() - t0:.0f} s", flush=True)
    d = {"note": "W monomials of character 41 of 0D0A9B9832EE (names of real_w_second_labels.json) that vanish exactly, older ones and new ones", "older zeros not found again": lost,
         "counts (degree, twist fields, result)": [[*k, v] for k, v in sorted(stat.items(), key=str)], "zero monomials": [n for n, y, w in res if y or w], "of them new": [n for n, y, w in res if y and not w]}
    with open(out, "w") as h:
        h.write(json.dumps(d, separators=(",", ":")) + "\n")
    print(*(f"{k} {v}" for k, v in sorted(stat.items(), key=str)), "older zeros lost", len(lost), f"{time.time() - t0:.0f} s", sep="\n", flush=True)


def rank(m):
    m = np.array(m, float)
    return int(np.linalg.matrix_rank(m, tol=1e-9)) if m.size else 0


def spaces(p, ex):
    """{product of multiplets: (monomials, their vectors on the invariants, rows of the vanishing ones)} for degree 5 and more."""
    out = defaultdict(lambda: ([], [], []))
    for f in monomials(p):
        ids = tuple(sorted(p.c.comp[j][0] for j in f))
        v = p.c.vector(list(f))
        out[ids][0].append(f)
        out[ids][1].append(v)
        if tuple(sorted(f)) in ex.zero:
            out[ids][2].append(v)
    return out


def table(labels, terms, mapp, zf, out):
    p, ex = setup(labels, terms, mapp, zf)
    c = p.c
    st = defaultdict(Counter)
    left, implied = [], []
    for ids, (fs, vs, zs) in spaces(p, ex).items():
        k = len(ids)
        st[k]["monomials"] += len(fs)
        n = rank(vs)
        st[k]["products"] += 1
        st[k]["invariants"] += n
        if k <= 4:
            val = [ex.value(f) for f in fs]
            st[k]["exact, not zero"] += sum(abs(x) > 1e-9 for x in val)
            st[k]["exact zero"] += sum(abs(x) <= 1e-9 for x in val)
            continue
        z = rank(zs)
        st[k]["zero by rule"] += len(zs)
        st[k]["unknown coefficients"] += n - z
        for f, v in zip(fs, vs, strict=True):
            if tuple(sorted(f)) not in ex.zero and rank([*zs, v]) == z:
                implied.append([c.name[j] for j in f])
        if n > z:
            nt = sorted({sum(ex.tw[i] for i in ex.expand(f)[0]) for f in fs})
            left.append({"degree": k, "multiplets": list(ids), "twist fields": nt[0], "invariants": n, "unknown": n - z, "monomials": [" ".join(c.name[j] for j in f) for f in fs if tuple(sorted(f)) not in ex.zero]})
    res = {"by degree": {k: dict(v) for k, v in sorted(st.items())}, "monomials that vanish by gauge invariance with the zeros": implied, "unknown": left}
    json.dump(res, open(out, "w"), indent=0)
    for k, v in sorted(st.items()):
        print(k, dict(v))
    print("implied", len(implied), implied[:6])
    for r in left:
        print(r["degree"], r["twist fields"], r["unknown"], len(r["monomials"]), r["monomials"][:3])


def load(labels, terms, mapp, zf):
    return setup(labels, terms, mapp, zf)


if __name__ == "__main__":
    {"zeros": zeros, "table": table}[sys.argv[1]](*sys.argv[2:])
