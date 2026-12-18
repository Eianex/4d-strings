#!/usr/bin/env python3
"""core-64: collect the local results into tests/data/core64.json (compact, < 200 kB).

Usage: python scripts/core64_collect.py. Reads local/core64 (census floors, c57.json, su5.json),
the core-32/39/45 checkpoints and tests/data/core50_scan.json. opus-5.5-high, 2026-12-17.
"""
import glob
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from strings4d import core_sixtyfour as m64  # noqa: E402

L = Path("/home/ubuntu/work/4d-strings/local")
OUT = L / "core64"


def census() -> dict:
    """Every census reading with its best uncapped information and verdict."""
    rows = {}
    for f in glob.glob(str(L / "core32/floors*.json")):
        for k, v in json.load(open(f)).items():
            if "3" in v and v["3"]["floor"] != "cap":
                rows[k] = {"floor": v["3"]["floor"], "src": "core32"}
            elif "3" in v:
                rows.setdefault(k, {"floor": "cap", "src": "core32"})
    for f in ["floors-0", "floors-1", "exact-0", "exact-1"]:
        for k, v in json.load(open(L / f"core39/{f}.json")).items():
            if "budget" in v and v["budget"]["floor"] not in (None, "cap"):
                rows[k] = {"floor": v["budget"]["floor"], "src": "core39"}
            elif "exact" in v and v["exact"]["floor"] != "cap":
                rows[k] = {"floor": v["exact"]["floor"], "src": "core39"}
    for k, v in json.load(open(L / "core39/recap-0.json")).items():
        if v["budget"]["floor"] not in (None, "cap"):
            rows[k] = {"floor": v["budget"]["floor"], "src": "core39"}
    for k, v in json.load(open(L / "core45/spectra.json")).items():
        if isinstance(v, dict) and (v.get("budget") or {}).get("floor") not in (None, "cap"):
            rows[k] = {"floor": v["budget"]["floor"], "src": "core45"}
    bal = json.load(open(L / "core45/bal-sweep.json"))
    for k, v in bal.items():
        if isinstance(v, dict) and (v.get("budget") or {}).get("floor") not in (None, "cap"):
            rows[f"A1+D4+E6+E8|{k}"] = {"floor": v["budget"]["floor"], "src": "core45"}
        elif isinstance(v, dict) and "uc" in v:
            rows.setdefault(f"A1+D4+E6+E8|{k}", {"floor": None if v["uc"] is None else "cap",
                                                 "src": "core45"})
    uc = {}
    for f in ["core32/filter.json", "core39/filter.json"]:
        for key, v in json.load(open(L / f)).items():
            for rd in ("direct", "conj"):
                if rd in v:
                    uc[f"{key}|{rd}"] = v[rd].get("uc")
    for k, v in json.load(open(L / "core45/spectra.json")).items():
        if isinstance(v, dict) and "uc" in v:
            uc[k] = v["uc"]
    for f in glob.glob(str(OUT / "floors-*.json")):
        for k, v in json.load(open(f)).items():
            if k not in rows or rows[k]["floor"] == "cap":
                rows[k] = {"floor": v["floor"], "src": "core64"}
    for k, u in uc.items():
        if k not in rows:
            rows[k] = {"floor": None if u is None else "cap", "src": "uc", "uc_none": u is None}
    audit = json.load(open(L / "core39/audit.json"))
    for k, a in json.load(open(OUT / "audit.json")).items():
        audit[k] = a
    out = {}
    for k, r in sorted(rows.items()):
        if k.startswith("c70"):
            r["frame_invalid"] = True             # R801: no consistent frame at c70
        a = audit.get(k)
        if k.startswith("c107") and r["floor"] == "5/3":
            a = {"attained": False, "net": {}, "k": "5/3"}   # R802: infimum, two families
        if a is not None:
            r["audit"] = {"attained": a["attained"],
                          "chiral_fractional": bool(m64.audit_net(a["net"])["chiral_fractional"]),
                          "k": a["k"]}
        if r["floor"] == "5/3" and (a is None or a["attained"]):
            r["su5"] = True                        # R621/R804: the SU(5) hypercharge
        r["verdict"] = m64.census_verdict(r)
        out[k] = {x: r[x] for x in ("floor", "src", "verdict")}
    return out


def pfamily() -> dict:
    d = json.load(open(ROOT / "tests/data/core50_scan.json"))
    c = Counter()
    for v in d["summary"].values():
        for f, n in v["fam"].items():
            c[abs(int(f))] += n
    return {"abs_fam": {str(k): v for k, v in sorted(c.items())},
            "n15_rejected": d["summary"]["shifts"].get("three_family_rejected", {})}


def main() -> None:
    data = {"ky_table": m64.ky_table(),
            "ky_minimal_adjoints": {k: [m64.minimal_adjoint_content(float(eval(k))),
                                        m64.minimal_adjoint_content(float(eval(k)), susy=True)]
                                    for k in ("5/3", "2", "8/3", "10/3")},
            "census": census(), "pfamily": pfamily()}
    for name in ("c57", "su5"):
        p = OUT / f"{name}.json"
        if p.exists():
            data[name] = json.loads(p.read_text())
    for r in (data.get("c57") or {}).get("near", {}).values():
        for h in ("True", "False"):
            f = r[f"flipped_keep_hidden_{h}"]
            f["first"] = [{"k_y": x["k_y"], "index": x["index"],
                           "n_exotic": len(x["exotic"]),
                           "n_chiral_fractional": len(x["chiral_fractional"])}
                          for x in f["first"]]
    for r in (data.get("su5") or {}).values():
        for i, f in r["flats"].items():
            if f:
                r["flats"][i] = {"k_y": f["k_y"], "attained": f["attained"],
                                 "index": f["audit"]["index"],
                                 "n_chiral_fractional_types": len(f["audit"]["chiral_fractional"]),
                                 "fractional": f["fractional"]}
    for r in (data.get("c57") or {}).get("sixa", {}).values():
        if "audit" in r:
            r["audit"] = {k: r["audit"][k] for k in ("index", "excess", "clean")} | {
                "n_exotic": len(r["audit"]["exotic"]),
                "n_chiral_fractional": len(r["audit"]["chiral_fractional"])}
    (ROOT / "tests/data/core64.json").write_text(json.dumps(data, indent=0, default=str))
    v = Counter(r["verdict"] for r in data["census"].values())
    print(len(data["census"]), v)


if __name__ == "__main__":
    main()
