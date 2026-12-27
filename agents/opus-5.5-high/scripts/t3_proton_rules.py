# ruff: noqa: E501, E741
"""Baryon and lepton number violation by classes at protected sets of T3, with two independent routines (task t3-proton).

count: classes of k_masses.Vacuum (colour and weak weights projected out, multiplicities).  roots: t3_vacuum_physics.Physics.table (explicit weights, corrected root).  agree: the numbers of allowed
udd, uude, QdL, LLe, QQQL are the same in both, for the same H_d class.  Every operator is given with the class it has: W = superpotential, K = Kaehler potential only (suppressed by one more power of
m_susy / M), 0 = neither.   Allowed is not non-zero.
best: over the choices of (H_u, H_d) with mu in K, up rank first, then fewest violations.   Run: python FILE OUT.json LIST.json ...   (LIST: sets of t3_small_scan.py or t3_small_list.py)
"""

import itertools
import json
import sys
from collections import Counter
from pathlib import Path

import k_masses as km
import numpy as np
from scipy.optimize import linear_sum_assignment
from t2_vacuum import Model

OPS = {"udd": ("u", "d", "d"), "QdL": ("Q", "d", "L"), "LLe": ("L", "L", "e"), "QQQL": ("Q", "Q", "Q", "L"), "uude": ("u", "u", "d", "e"), "LH": ("L", "H")}


def yukawas(v, l):
    """Ranks for the three families alone (same convention as Vacuum.yukawas): one entry for each class of H_u whose partner in K is a light L."""
    w, out = ({v.cw}, {v.cw, v.zero}), []

    def rank(a, b, h):
        m = [np.array([[v.add(x, y, h) in s for y in flat(b)] for x in flat(a)], int) for s in w]
        return [int(z[linear_sum_assignment(-z)].sum()) for z in m]

    for hu in v.light["H"]:
        hd = v.cl([-a for a in hu])
        out.append({"classes": (hu, hd), "mu": "K", "up": rank(l["Q"], l["u"], hu), "down": rank(l["Q"], l["d"], hd), "lepton": rank(l["L"], l["e"], hd)})
    return out


def flat(c):
    return [x for x, n in c.items() for _ in range(n)]


def number(v, light, kinds, hd=None, hu=None):
    """{W or K: number of operators}: products of light fields, two equal kinds antisymmetric except Q (colour-weak contractions let three Q of two classes in; one class three times needs three families)."""
    f = {k: flat(light.get(k, {})) for k in set(kinds)}
    if "L" in f and hd is not None:
        f["L"].remove(hd)
    if "H" in f and hu is not None:
        f["H"] = [hu]
    one = []
    for k in dict.fromkeys(kinds):
        n = kinds.count(k)
        idx = range(len(f[k]))
        c = itertools.combinations(idx, n) if k != "Q" or n == 1 else itertools.combinations_with_replacement(idx, n)
        one.append([(tuple(f[k][i] for i in t)) for t in c])
    out = {"W": 0, "K": 0}
    for t in itertools.product(*one):
        s = v.name(v.add(*(x for p in t for x in p)))
        if s in out:
            out[s] += 1
    return out


def families(v):
    """The light fields without the pairs that K joins, by class; None if some pair stays massless.  A pair of K has opposite classes, so what is left of d in the class c is d(c) - dbar(-c): no mixing angle
    enters.  In H all but the light H_u leave too (their partners L are in the opposite class)."""
    out = {}
    for k, o in (("Q", "Qb"), ("u", "ub"), ("d", "db"), ("e", "eb"), ("L", "H")):
        n = Counter(v.light[k])
        n.subtract(Counter({v.cl([-a for a in c]): z for c, z in v.light[o].items()}))
        if min(n.values(), default=0) < 0:
            return None
        out[k] = +n
    return out


def rules(v, chiral=False):
    """One entry for every choice of Higgs classes with mu from K.  chiral: only the three families and one Higgs pair, the K pairs integrated out."""
    out = []
    l = v.light
    if chiral:
        l = families(v)
        if l is None:
            return []
    for y in yukawas(v, l) if chiral else v.yukawas():
        if y["mu"] != "K":
            continue
        hu, hd = y["classes"]
        out.append({"up": y["up"], "down": y["down"], "lepton": y["lepton"], "ops": {o: number(v, l, k, None if chiral else hd, hu) for o, k in OPS.items()}})
    return out


def pairs(v, fam=None):
    """Proton decay through an extra pair d (3bar, 1, 1/3) + D (3, 1, -1/3), the only extra pair that couples to a quark-quark and to a quark-lepton pair of the families in one renormalisable step.
    {path: number of classes of extra d where both cubic couplings are in the class of W}.  6: exchange of one scalar, 1 / M^2.  5: through the mass M of the pair, 1 / M."""
    fam, l, out = fam or families(v), v.light, Counter()
    have = lambda kinds, c: any(v.add(*t, c) == v.cw for t in itertools.product(*[fam[k] for k in kinds]))  # noqa: E731
    for e in l["db"]:
        c = v.cl([-a for a in e])
        ql, qq, ue = have("QL", c), have("QQ", e), have("ue", e)
        ud = any(v.add(u, d, c) == v.cw and (d != c or l["d"][c] > 1) for u in fam["u"] for d in fam["d"])
        out["6: QLd, udd"] += ql and ud
        out["6: QQD, ueD"] += qq and ue
        out["5: QLd, QQD"] += ql and qq
        out["5: udd, ueD"] += ud and ue
    return dict(out)


def dangerous(ops):
    """Renormalisable proton decay needs udd and (QdL or LLe or LH); the count of the two factors."""
    return ops["udd"]["W"] * (ops["QdL"]["W"] + ops["LLe"]["W"] + ops["LH"]["W"])


def study(m, S, ph=None):
    v = km.table_model(m, S)
    r = rules(v)
    r.sort(key=lambda x: (dangerous(x["ops"]) > 0, x["up"][0] == 0, x["ops"]["udd"]["W"] > 0, -x["up"][0] - x["down"][0] - x["lepton"][0]))
    if ph:
        t = ph.table(S)
        a = {"udd": t["udd"], "uude": t["uude"]}
        b = {k: number(v, v.light, OPS[k])["W"] for k in a}
        c = sorted((h["QdL"], h["LLe"], h["QQQL"]) for h in t["H_d choices"])
        d = sorted({tuple(number(v, v.light, OPS[k], hd)["W"] for k in ("QdL", "LLe", "QQQL")) for hd in v.light["L"]})
        assert a == b and sorted(set(c)) == d, (a, b, c, d)
    return r


if __name__ == "__main__":
    from t3_vacuum_physics import Physics

    m, out = Model(km.DATA / "t3_vacuum_table.json.gz"), []
    ph = Physics(m)
    for p in sys.argv[2:]:
        d = json.loads(Path(p).read_text())
        for r in d["sets"] if isinstance(d, dict) else d:
            x = study(m, r["S"], ph)
            out.append({k: r[k] for k in ("content", "S", "sources") if k in r} | {"rules": x})
    Path(sys.argv[1]).write_text(json.dumps(out))
    print(len(out), "sets, the two routines agree in all")
    for name, f in (("udd not in W", lambda o: o["udd"]["W"] == 0), ("no renormalisable decay", lambda o: dangerous(o) == 0), ("no udd, uude, QQQL in W", lambda o: o["udd"]["W"] + o["uude"]["W"] + o["QQQL"]["W"] == 0), ("no violation in W", lambda o: all(o[k]["W"] == 0 for k in OPS))):
        g = [(r, x) for r in out for x in r["rules"][:99] if f(x["ops"])]
        print("==", name, len({tuple(r["S"]) for r, _ in g}))
        for r, x in sorted(g, key=lambda z: (-z[1]["up"][0] - z[1]["down"][0] - z[1]["lepton"][0]))[:12]:
            print("  ", r["content"], len(r["S"]), "sources", r.get("sources"), "up", x["up"], "down", x["down"], "lepton", x["lepton"], {k: tuple(z.values()) for k, z in x["ops"].items()})
