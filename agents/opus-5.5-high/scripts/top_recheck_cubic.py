# ruff: noqa: E501
"""Cubic Q u H_u of A2^3 strings under one filter after another (task top-recheck).

Filters, each on top of the one before:
  0  gauge charges (whole left momentum fixed by the exchange), sectors, H-momentum: the filter that failed in M26
  P  right momentum, plane by plane (planes 1 and 2: the part fixed by the exchange)
  N  whole left and right lattice momentum when no field sits in an exchange sector: some choice of images adds up to zero
  C  exact amplitude with every phase (higher_couplings_amplitude.cubic), against the closed form of a2cubed_couplings.Odd times sqrt 2
Control per string: the whole list of cubics obeys the Ward identities of all gauge generators, which are built from the lattice without any
amplitude (degree6_audit): dropping one component of a true coupling, or keeping one component of a false one, breaks an identity.
Run: python FILE OUT.json KEY,KEY,...      KEY = 0..77, a key of a2cubed_wide.json or of wide2*.json
"""

import itertools
import json
import pickle
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_couplings as co
import a2cubed_rank_fields as rf
import a2cubed_rules as ru
import allorders_labels as lab
import degree6_audit as au
import numpy as np

DATA = ru.DATA
LAB = {"Q": (0, 1, 1, 1), "u": (0, -1, 0, -4), "H": (0, 0, -1, 3), "d": (0, -1, 0, 2), "L": (0, 0, -1, -3)}


def load(key):
    """(rf.Fields, d of the exchange sectors, lattice case)."""
    if key.isdigit():
        r = next(r for r in map(json.loads, open(DATA / "a2cubed_check.jsonl", encoding="utf8")) if r["row"] == int(key))
        k = next(x for x in r["models"] if x["difference with the author's index, all charges"] == 0)
        path = DATA / "a2cubed_definitions.json"
        case = cm.load(path, int(key))[0]["case"]
        return rf.load(path, int(key), k["order"], k["torsion"]), case
    m = lab.model(key)
    with tempfile.TemporaryDirectory() as d:
        return rf.load(lab.defs(m, d), 0, m["order"], m["torsion"]), m["case"]


def stages(fl, A, B, C):
    """{(i, j, k): last filter passed}."""
    by = {}
    for k in C:
        by.setdefault(fl.f[k].charge, []).append(k)
    out = {}
    for i, j in itertools.product(A, B):
        for k in by.get(tuple(-a - b for a, b in zip(fl.f[i].charge, fl.f[j].charge, strict=True)), ()):
            why = fl.allowed((i, j, k), True)
            if why not in ("S", "H", "G"):
                out[i, j, k] = why or "ok"
    return out


def older(fl):
    """Number of cubic monomials that pass charges, sectors and H-momentum only."""
    by, q, n = {}, np.array([x.charge for x in fl.f]), 0
    for i, x in enumerate(fl.f):
        by.setdefault(x.charge, []).append(i)
    for i, j in itertools.combinations_with_replacement(range(len(q)), 2):
        n += sum(k >= j and fl.allowed((i, j, k), True) in ("", "P", "N") for k in by.get(tuple((-q[i] - q[j]).tolist()), ()))
    return n


def flip(fl):
    """Labels with the convention that the net number of Q is +3 (the loader of a2cubed_rules asks for exactly 3 fields Q)."""
    n = Counter(x.lab for x in fl.f)
    if n[0, 1, 1, 1] < n[1, 0, 1, -1]:
        for x in fl.f:
            x.lab = (x.lab[1], x.lab[0], x.lab[2], -x.lab[3])
        n = Counter(x.lab for x in fl.f)
    assert n[0, 1, 1, 1] - n[1, 0, 1, -1] == 3


def exact(fl):
    """(amplitude, new numbers, generators, all cubics allowed)."""
    m, c3 = fl.m, ru.cubic(fl)
    d = {"f": [(x.n, np.array(x.charge), np.array(x.odd), x.pr, x.ro, x.r, x.lab) for x in fl.f], "gram": fl.lat.gram, "nu": fl.lat.nu, "gr": m.gr,
         "sig": m.sig, "s": fl.s, "vec": [(pl, pr) for _, pl, pr, _, lv, _ in ru.states(m, 1.0) if lv == 0], "d": m.d, "terms": {3: c3}, "lev": [x.lev for x in fl.f]}
    with tempfile.NamedTemporaryFile(suffix=".pkl") as h:
        pickle.dump(d, h)
        h.flush()
        amp, d2, gens = au.load(h.name)
    return amp, d2, gens, c3


def study(key):
    t0 = time.time()
    f, case = load(key)
    fl = ru.Fields(model=f.mod, frame=f.fr)
    flip(fl)
    odd = co.Odd(fl)
    amp, d, gens, c3 = exact(fl)
    by = {n: [i for i, x in enumerate(fl.f) if x.lab == w] for n, w in LAB.items()}
    r = {"case": case, "d": int(f.mod.d), "fields": len(fl.f), "Q, u, H_u": [len(by[x]) for x in "QuH"]}

    def value(t):
        """(closed form, |amplitude| or None if a field carries an oscillator)."""
        a = float(np.sqrt(2) * odd.coefficient([co.part(fl.f[i]) for i in t]))
        n = [d["new"].get(i) for i in t]
        return a, None if None in n else float(np.sqrt(2) * abs(complex(amp.cubic(tuple(n)))))
    for name, (a, b, c) in {"Q u H_u": "QuH", "Q d L": "QdL"}.items():
        st = stages(fl, by[a], by[b], by[c])
        good = [t for t, w in st.items() if w == "ok"]
        val = {t: value(t) for t in good}
        r[name] = {"charges, sectors, H": len(st), "+ right momentum": sum(w != "P" for w in st.values()), "+ images": len(good),
                   "y / g": dict(Counter(str(round(v[0], 6)) for v in val.values())), "|amplitude - closed form|, most": max((abs(v[0] - v[1]) for v in val.values() if v[1] is not None), default=None),
                   "with an oscillator": sum(v[1] is None for v in val.values()), "fields in exchange sectors": dict(Counter(str(sum(fl.f[i].n[0] % 2 for i in t)) for t in good)),
                   "H_u or L before, now": [len({t[2] for t in st}), len({t[2] for t in good})],
                   "terms": [[[[*fl.f[i].n], list(map(int, fl.f[i].charge))] for i in t] + [round(val[t][0], 6)] for t in good]}
    w = au.Identities(gens, au.algebra(amp, gens)[1])
    c = {t: complex(amp.cubic(t)) for t in d["terms"][3]}
    bad, n, k = w.worst(c)
    r |= {"cubics by charges, sectors, H": older(fl), "cubics": len(c3), "with an oscillator": len(c3) - len(c), "equal to zero": sum(abs(v) < 1e-9 for v in c.values()), "Ward: largest violation, identities, with two terms or more": [bad, n, k], "seconds": round(time.time() - t0)}
    return json.loads(json.dumps(r, default=lambda x: x.item()))


if __name__ == "__main__":
    p = Path(sys.argv[1])
    res = json.loads(p.read_text()) if p.exists() else {}
    for k in sys.argv[2].split(","):
        if k not in res:
            res[k] = study(k)
            print(k, json.dumps({a: b for a, b in res[k].items() if not isinstance(b, dict)}), json.dumps({a: b for a, b in res[k]["Q u H_u"].items() if a != "terms"}), flush=True)
            p.write_text(json.dumps(res, default=lambda x: x.item()) + "\n")
