"""R1021: the exact hypercharge solver of core_sixtyseven on the 60 index-3 V* models (core-61).

Usage: python scripts/core67_scan.py [WORKERS] [--vacuum]   (default 2; tests/data/core67.json)
For every model and every level-1 SU(3)_c x SU(2)_L with net (3, 2) index 3, the vev route
(Y commutes with SU(3)_c x SU(2)_L and with every factor not holding colour or weak SU(2); the
factors holding them are broken by vevs: 3-3-1 when weak SU(2) sits in an SU(3), SU(4)_c when
colour sits in an SU(4)), without the anomaly condition Y.T = 0 and without any k_Y bound or
charge quantisation at the partition stages (a superset of every physical choice).
--anyy (R1021): any_y (every normalisation / quantisation, the (1, 1) stage included) on the
models without lattice hits.
--candidates (R1023-R1025): candidate_report on every model with a hit.
--vacuum (R1022): for every 3-3-1 / SU(4)_c embedding, the field table (route_table), the
Cartan-level D-flat breaking vacuum with the FI term (d_flat_breaking) and the F-term check of
its support to degree 6 with the literature rules (f_flat_check).

Author: opus-5.5-high (2026-12-17), #130.
"""

from __future__ import annotations

import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_sixtyseven as c67  # noqa: E402


def run(i: int) -> dict:
    g, m = c67.models()[i]
    out = []
    for e in c67.embeddings(m):
        r = c67.solve(m, e, c67.KSEARCH, anomaly_free=False)
        out.append({"route": c67.route(e), "colour": e["colour"], "weak": e["weak"],
                    "q": e["q"], "basis_dim": len(r["basis"]), "items": r["items"],
                    "stages": {str(k): v for k, v in r["stages"].items()},
                    "subspaces": r["subspaces"], "hits": len(r["hits"])})
    return {"model": i, "group": g, "embeddings": out}


def run_vacuum(i: int) -> dict:
    g, m = c67.models()[i]
    out = []
    for e in c67.embeddings(m):
        if c67.route(e) == "commuting":
            continue
        tab = c67.route_table(m, e)
        d = c67.d_flat_breaking(m, e)
        f = c67.f_flat_check(m, [p for _, p, _ in d.get("support", [])], 6) if d["feasible"] \
            else None
        out.append({"route": c67.route(e), "table": tab,
                    "dflat": {k: v for k, v in d.items() if k != "support"},
                    "support": [(s, [str(x) for x in p], v) for s, p, v in d.get("support", [])],
                    "fterms": None if f is None else len(f["terms"]),
                    "fterm_degree": None if not f or not f["terms"] else f["terms"][0]["degree"]})
    return {"model": i, "group": g, "embeddings": out}


def run_candidates(i: int) -> dict:
    g, m = c67.models()[i]
    out = []
    for e in c67.embeddings(m):
        if c67.route(e) == "commuting":
            continue
        out.append({"route": c67.route(e), **c67.candidate_report(m, e)})
    return {"model": i, "group": g, "embeddings": out}


def run_anyy(i: int) -> dict:
    g, m = c67.models()[i]
    return {"model": i, "group": g,
            "embeddings": [{"route": c67.route(e), **c67.any_y(m, e)} for e in c67.embeddings(m)
                           if c67.route(e) != "commuting"]}


def main() -> None:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    workers = int(args[0]) if args else 2
    vac = "--vacuum" in sys.argv
    fn, key = (run_vacuum, "vacuum") if vac else (run, "scan")
    idx = list(range(len(c67.models())))
    if "--anyy" in sys.argv:          # models with lattice hits are skipped (R1021 already)
        hits = json.loads((ROOT / "tests" / "data" / "core67.json").read_text())["scan"]
        idx = [r["model"] for r in hits if not any(x["hits"] for x in r["embeddings"])]
        fn, key = run_anyy, "any_y"
    if "--candidates" in sys.argv:
        hits = json.loads((ROOT / "tests" / "data" / "core67.json").read_text())["scan"]
        idx = [r["model"] for r in hits if any(x["hits"] for x in r["embeddings"])]
        fn, key = run_candidates, "candidates"
    t = time.time()
    with mp.Pool(workers) as pool:
        res = []
        for r in pool.imap_unordered(fn, idx):
            res.append(r)
            print(r["model"], r["group"], round(time.time() - t), flush=True)
    res.sort(key=lambda r: r["model"])
    p = ROOT / "tests" / "data" / "core67.json"
    data = json.loads(p.read_text()) if p.exists() else {}
    data[key] = res
    p.write_text(json.dumps(data, indent=1) + "\n")


if __name__ == "__main__":
    main()
