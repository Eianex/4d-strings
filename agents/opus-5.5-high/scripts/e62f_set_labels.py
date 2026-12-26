# ruff: noqa: E501
"""Raw labels of every massless field of one model of wide2.json, and the phases of its stored Z3 characters (e62f-set).

Only the published spectrum is taken from the repository engine (rf.Fields) and the label group (for the characters); no selection rule is used here.
Run: python FILE KEY OUT.pkl
"""

import json
import pickle
import sys
import tempfile
from pathlib import Path

import a2cubed_51_neutrinos_models as mo
import a2cubed_51_neutrinos_scan as sc
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np

DATA = Path(__file__).resolve().parent.parent / "data"


def main(key, out):
    m = next(x for x in json.loads((DATA / "wide2.json").read_text(encoding="utf8"))["models"] if x["key"] == key)
    cases = json.loads((DATA / "a2cubed_wide.json").read_text(encoding="utf8"))["cases"]
    cases = {k: v | {"432 chi": v.get("432 chi", [0] * 22)} for k, v in cases.items()}
    m = m | {"case": str(m["case"])}
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "defs.json"
        p.write_text(json.dumps({"cases": cases, "models": [m] * 21}), encoding="utf8")
        f = rf.load(str(p), 0, m["order"], m["torsion"])
        mo.DEFS = str(p)
        c = sc.Case(0, m["order"], m["torsion"])
    g = ps.Group(f)
    chis = {}
    for line in open(DATA / "wide2_filters_ceiling.jsonl", encoding="utf8"):
        r = json.loads(line)
        if r["key"] == key and r["K"] == 6:
            chis.setdefault(tuple(r["chi"]), {k: r[k] for k in ("symmetry", "invariant", "phases", "net N")} | {"tops": list(r["tops"])})
    q = np.array([mult["high"][h] for mult in f.mult for h in range(mult["hdim"])], dtype=np.int64)
    ids = [(x["id"], h) for x in f.mult for h in range(x["hdim"])]
    assert all(np.array_equal(c.q[c.top[k]].astype(np.int64), v) for k, v in zip(ids, q, strict=True)), "same components"
    co = np.array([c.co[c.top[k]] for k in ids], dtype=np.int64)
    # characters of the charge lattice: phases of the broken roots follow from the same linear map
    lin, *_ = np.linalg.lstsq(c.q.astype(float), c.co.astype(float), rcond=None)
    rc = np.rint(f.roots @ lin).astype(np.int64)
    assert np.abs(f.roots @ lin - rc).max() < 1e-4 and np.abs(q @ lin - co).max() < 1e-4
    chars = [v | {"chi": list(k), "field": (co @ np.array(k) % 3).tolist(), "roots": (rc @ np.array(k) % 3).tolist()} for k, v in chis.items()]
    lat = f.lat
    mult = [{"g": x["g"], "rB": x["rB"], "PR": x["PR"], "types": x["types"], "high": x["high"], "hid": x["hid"], "sm": x["sm"], "dim": x["dim"],
             "odd": [sorted(set(x["odd"][tuple(int(v) for v in q)])) for q in x["high"]]} for x in f.mult]
    fac = [{"simple": z.s, "level": z.level, "irreps": {x["hid"][k]: z.irrep(x["hid"][k]) for x in f.mult}} for k, z in enumerate(f.factors)]
    with open(out, "wb") as h:
        pickle.dump({"key": key, "mult": mult, "trace": np.array(f.t, dtype=float), "gram": lat.gram, "proj": lat.proj, "U": rf.en.U, "UR": rf.UR, "roots": f.roots, "sm": f.sm, "y": f.y, "flip": f.flip,
                     "factors": fac, "eat type": g.eat_type, "chars": chars, "rank": f.rank}, h)  # fmt: skip
    print(key, len(mult), "multiplets", sum(len(x["high"]) for x in mult), "components; factors", [(len(z["simple"]), z["level"]) for z in fac], "eaten", g.eat_type, "characters", len(chars), "rank", f.rank, f"{cm.memory():.0f} MB")


if __name__ == "__main__":
    main(*sys.argv[1:])
