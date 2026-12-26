# ruff: noqa: E501
"""Raw labels of every massless field of one model and its exact proton symmetries, for any content (task allorders-scan; general form of e62f_set_labels.py).

The spectrum is that of the repository engine (rf.Fields). The characters of order 2 and 3 are those of a2cubed_filters_all.characters (equal for the three families, every extra
pair can weigh, Yukawas and mu allowed) that are a matter parity, B + L - 2Y or a baryon triality; B + L - 2Y with net N <= 0 is left out, as in the filters. A class is a set of
characters with the same invariant neutral fields and the same phases on every other field. `flat`: the Cartan part of D = 0 has a solution with all invariant fields.
Run: python FILE KEY OUT.pkl
"""

import json
import pickle
import sys
import tempfile
from collections import Counter
from pathlib import Path

import a2cubed_51_neutrinos_models as mo
import a2cubed_51_neutrinos_scan as sc
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np
from scipy.optimize import linprog

DATA = Path(__file__).resolve().parent.parent / "data"
TYPE = {(2, 1, 0): "matter parity", (3, 1, 1): "B+L-2Y", (3, 2, 2): "B+L-2Y", (3, 1, 2): "baryon triality", (3, 2, 1): "baryon triality"}
PAIR = {"Q": "Qb", "u": "ub", "d": "db", "e": "eb", "L": "H"}


def model(key):
    """Definition of a model: key, case, 432 h, 432 s, frame, order, torsion."""
    for f in ("wide2.json", "wide2_b.json", "wide2_c.json"):
        if (DATA / f).exists():
            for x in json.loads((DATA / f).read_text(encoding="utf8"))["models"]:
                if x["key"] == key:
                    return x | {"case": str(x["case"])}
    for x in json.loads((DATA / "a2cubed_wide.json").read_text(encoding="utf8"))["models"]:
        if x["key"] == key:
            o, t = x["engine (order of planes, torsion)"]
            return x | {"case": str(x["case"]), "order": o, "torsion": t}
    raise KeyError(key)


def defs(m, d):
    cases = json.loads((DATA / "a2cubed_wide.json").read_text(encoding="utf8"))["cases"]
    cases = {k: v | {"432 chi": v.get("432 chi", [0] * 22)} for k, v in cases.items()}
    p = Path(d) / "defs.json"
    p.write_text(json.dumps({"cases": cases, "models": [m] * 21}), encoding="utf8")
    return str(p)


def phases(c, val, p):
    """Phase of the three light Q, u, d, e, L and of H_u, H_d (as a2cubed_alist_ceiling.phases)."""
    out = {}
    for t, b in PAIR.items():
        n = Counter(int(val[c.top[k]]) for k in c.top if c.name[k] == t)
        n.subtract(Counter(int(-val[c.top[k]] % p) for k in c.top if c.name[k] == b))
        out[t] = max(range(p), key=lambda z: n[z])
    out["Hu"] = -(out["Q"] + out["u"]) % p
    out["Hd"] = -out["Hu"] % p
    assert (out["Q"] + out["d"] + out["Hd"]) % p == 0 and (out["L"] + out["e"] + out["Hd"]) % p == 0
    return out


def main(key, out):
    import a2cubed_filters_all as al

    m = model(key)
    with tempfile.TemporaryDirectory() as d:
        p = defs(m, d)
        f = rf.load(p, 0, m["order"], m["torsion"])
        mo.DEFS = p
        c = sc.Case(0, m["order"], m["torsion"])
    g = ps.Group(f)
    q = np.array([mult["high"][h] for mult in f.mult for h in range(mult["hdim"])], dtype=np.int64)
    ids = [(x["id"], h) for x in f.mult for h in range(x["hdim"])]
    assert all(np.array_equal(c.q[c.top[k]].astype(np.int64), v) for k, v in zip(ids, q, strict=True)), "same components"
    co = np.array([c.co[c.top[k]] for k in ids], dtype=np.int64)
    lin, *_ = np.linalg.lstsq(c.q.astype(float), c.co.astype(float), rcond=None)
    rc = np.rint(f.roots @ lin).astype(np.int64)
    assert np.abs(f.roots @ lin - rc).max() < 1e-4 and np.abs(q @ lin - co).max() < 1e-4
    chars, classes, seen, left = [], [], {}, Counter()
    for p in (3, 2):
        for chi, h, el in al.characters(c, p):
            name = TYPE.get((p, h, el))
            if not name:
                left["other symmetry"] += 1
                continue
            v, ev = al.even(c, chi, p)
            z = Counter(int(v[i]) for _, i in c.neutral)
            net = z[el] - z[-el % 3] if p == 3 else 0
            if name == "B+L-2Y" and net <= 0:
                left["B+L-2Y with net N <= 0"] += 1
                continue
            same = name, tuple(sorted(a for a, _ in ev)), tuple(int(v[c.top[k]]) for k in sorted(c.top) if c.name[k] != "1")
            if same not in seen:
                a = c.a[[i for _, i in ev]].T
                flat = bool(len(ev)) and linprog(np.zeros(len(ev)), A_eq=a, b_eq=-c.t, bounds=(0, None), method="highs").status == 0
                seen[same] = len(classes)
                classes.append({"symmetry": name, "order": p, "invariant": len(ev), "flat": flat, "first": len(chars), "characters": 0, "phases": phases(c, v, p), "net N": net})
            classes[seen[same]]["characters"] += 1
            chars.append({"symmetry": name, "order": p, "class": seen[same], "invariant": len(ev), "phases": phases(c, v, p), "net N": net, "chi": [int(x) for x in chi],
                          "field": (co @ np.array(chi, dtype=np.int64) % p).tolist(), "roots": (rc @ np.array(chi, dtype=np.int64) % p).tolist()})  # fmt: skip
    lat = f.lat
    mult = [{"g": x["g"], "rB": x["rB"], "PR": x["PR"], "types": x["types"], "high": x["high"], "hid": x["hid"], "sm": x["sm"], "dim": x["dim"],
             "odd": [sorted(set(x["odd"][tuple(int(v) for v in q)])) for q in x["high"]], "odd of every weight": {k: sorted(set(v)) for k, v in x["odd"].items()}} for x in f.mult]  # fmt: skip
    fac = [{"simple": z.s, "level": z.level, "irreps": {x["hid"][k]: z.irrep(x["hid"][k]) for x in f.mult}} for k, z in enumerate(f.factors)]
    with open(out, "wb") as h:
        pickle.dump({"key": key, "mult": mult, "trace": np.array(f.t, dtype=float), "gram": lat.gram, "proj": lat.proj, "U": rf.en.U, "UR": rf.UR, "roots": f.roots, "sm": f.sm, "y": f.y, "flip": f.flip,
                     "factors": fac, "eat type": g.eat_type, "chars": chars, "classes": classes, "rank": f.rank}, h)  # fmt: skip
    print(key, "case", m["case"], len(mult), "multiplets", sum(len(x["high"]) for x in mult), "components; factors", [(len(z["simple"]), z["level"]) for z in fac], "eaten", g.eat_type, "rank", f.rank,
          "| types", dict(Counter(str(t) for x in mult for t in x["types"])), f"{cm.memory():.0f} MB")  # fmt: skip
    print("characters", len(chars), "left out", dict(left), "| classes:")
    for i, z in enumerate(classes):
        print(" ", i, json.dumps(z))


if __name__ == "__main__":
    main(*sys.argv[1:])
