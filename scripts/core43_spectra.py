"""core-43 (R780-R784): full chiral spectra, anomaly checks, the R730 filter and the confined
three-family search on the 52 sampled Wilson-line models of core-41 (R764).

Each model: LLL-reduced neighbour lattice, core-21 sector weights (untwisted, theta, theta^2,
theta^3 by sigma class), every theta^2 / theta^3 chirality class choice screened by the
Green-Schwarz form of the cubic anomaly, the full spectrum at the anomaly-free choice, its
anomaly checks, the content under every level-1 su(3)_c x su(2)_L and the confined search.
About 5 minutes per type-B model, 15 per type A, on one core. Results are merged into
tests/data/core43.json after every model (resumable).

Usage: python scripts/core43_spectra.py [--worker i --workers n] [--only TYPE,...]
"""

from __future__ import annotations

import fcntl
import itertools
import json
import sys
import time

from strings4d import core_fortyone as c41
from strings4d import core_fortythree as c43

ORDER = {"B'": 0, "B": 1, "C'": 2, "C": 3, "A": 4}
KEEP_RAW = {"B", "B'"}          # full spectra stored for one model of each of these types


def type_of(row: dict) -> str:
    g0 = sorted((n, float(lv)) for n, lv in row["g0"])
    if row["roots"] == "D4 + E8^2":
        return "A"
    if row["roots"] == "A2^3 + E6^2":
        return "B'" if ("su(2)", 1.0) in g0 else "B"
    return "C'" if ("su(2)", 1.0) in g0 else "C"


def jobs() -> list:
    out = []
    for key, rec in c41.load()["g0_samples"].items():
        for j, row in enumerate(rec["rows"]):
            out.append((ORDER[type_of(row)], key, j, type_of(row), row))
    return sorted(out)


def merge(name: str, rec: dict) -> None:
    lock = open(c43.DATA.with_suffix(".lock"), "w")
    fcntl.flock(lock, fcntl.LOCK_EX)
    try:
        data = json.loads(c43.DATA.read_text()) if c43.DATA.exists() else {"models": {}}
        if rec.get("raw") is not None:
            t = rec["type"]
            if any(m.get("raw") is not None and m["type"] == t for m in data["models"].values()):
                rec = {k: v for k, v in rec.items() if k != "raw"}
        data["models"][name] = rec
        c43.DATA.write_text(json.dumps(c43.to_json(data), indent=1))
    finally:
        fcntl.flock(lock, fcntl.LOCK_UN)


def done() -> set:
    if not c43.DATA.exists():
        return set()
    return set(json.loads(c43.DATA.read_text())["models"])


def control_nb() -> dict:
    """Gamma itself (the D4 + E8^2 point without Wilson line), for comparison with type A."""
    import numpy as np

    pt = c41.point()
    eye = np.array([[c43.F(int(i == j)) for j in range(28)] for i in range(28)], dtype=object)
    nb = {"basis": eye, "binv": eye, "gram": pt["gm"].astype(object),
          "g": pt["g"].astype(object)}
    return {**nb, "smith_size": c43.smith_size(nb)}


def run(key: str, j: int, typ: str, row: dict) -> dict:
    t0 = time.time()
    idx = c43.sample_index(key, j) if key != "control" else -1
    nb = c43.model(key, idx) if key != "control" else control_nb()
    print("  model", key, j, round(time.time() - t0), flush=True)
    sw = c43.sector_weights(nb, f"{key}#{idx}")
    print("  weights", round(time.time() - t0), flush=True)
    scan = []
    for cl in itertools.product(sorted(sw["g2"]), sorted(sw["g2"]), sorted(sw["g3"])):
        if cl[0] == cl[1]:
            continue
        a = c43.quick_anomaly(sw, cl)
        scan.append({"classes": list(cl), "res": a["res"], "c": abs(a["c"])})
    good = [s["classes"] for s in scan if s["res"] < 1e-6 and abs(s["c"] - 1 / 12) < 1e-6]
    rec = {"line": key, "sample": j, "index": idx, "type": typ, "g0_core41": row["g0"],
           "class_counts": {str(k): {str(c): len(v) for c, v in sorted(sw[f"g{k}"].items())}
                            for k in (2, 3)},
           "theta_relations": sw["theta_relations"], "anomaly_free_classes": good,
           "smith_size": nb["smith_size"],
           "best_residuals": sorted(s["res"] for s in scan)[:3]}
    if len(good) == 1:
        raw = c43.raw_of(sw, tuple(good[0]), f"{key}#{idx}")
        print("  raw", round(time.time() - t0), flush=True)
        an = c43.anomaly_checks(raw)
        from collections import Counter
        rec.update(sectors=dict(Counter(raw["sectors"])), factors=raw["factors"],
                   levels=[str(fd["level"]) for fd in c43.c38.factor_data(raw)], anomaly=an,
                   states=len(raw["q"]))
        rec["irreps_sorted_dims"] = c43.irreps_summary(raw)
        print("  irreps", round(time.time() - t0), flush=True)
        sm = c43.sm_content(raw)
        print("  sm", round(time.time() - t0), flush=True)
        rec["sm"] = [{k: v for k, v in s.items() if k != "irreps"} for s in sm]
        rec["confined"] = []
        for s in sm:
            # types B, B': every glue class up to 6; type A (the D4 + E8^2 algebra, 432 glue
            # classes per embedding): the R730 window classes (k_min 4/3, 3/2) up to 1.7
            rows = (c43.confined_scan(raw, s["colour"], tuple(s["weak"]), cap=1.7,
                                      window_only=True) if typ == "A" else
                    c43.confined_scan(raw, s["colour"], tuple(s["weak"]), cap=6.0))
            rec["confined"].append({"colour": s["colour"], "weak": s["weak"],
                                    "floors": sorted({r["exact"] for r in rows
                                                      if r["exact"] is not None}),
                                    "glue_classes": len(rows), "window_only": typ == "A"})
        if typ in KEEP_RAW:
            rec["raw"] = raw
            rec["irreps"] = [s["irreps"] for s in sm]
    rec["seconds"] = round(time.time() - t0)
    return rec


def main() -> None:
    args = sys.argv[1:]
    w = int(args[args.index("--worker") + 1]) if "--worker" in args else 0
    n = int(args[args.index("--workers") + 1]) if "--workers" in args else 1
    only = set(args[args.index("--only") + 1].split(",")) if "--only" in args else None
    todo = [x for i, x in enumerate(jobs()) if i % n == w]
    if "--control" in args:
        todo = [(0, "control", 0, "control", {"g0": []})]
    for _, key, j, typ, row in todo:
        name = f"{key}|{j}"
        if name in done() or (only and typ not in only):
            continue
        rec = run(key, j, typ, row)
        merge(name, rec)
        print(name, typ, rec.get("anomaly_free_classes"), rec.get("sm"), rec.get("confined"),
              rec["seconds"], flush=True)


if __name__ == "__main__":
    main()
