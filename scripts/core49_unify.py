"""core-49 (R843-R845): one-loop unification scans for the P47 class; writes
tests/data/core49_unification.json and tests/data/core49_reports.json (from the rank output).

Usage: python scripts/core49_unify.py [REPORTS.jsonl]   (default local/core49/reports.jsonl)
Author: opus-5.5-high (2026-12-17), #130.
"""

from __future__ import annotations

import collections
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_fortynine as c  # noqa: E402

FRAG_CAPS = {"D": 20, "L": 20, "Q": 3, "U": 3, "E": 3, "G": 1, "T": 1, "X": 1, "sG": 1,
             "sT": 1, "sL": 20}
UNIT_CAPS = {"5": 20, "10": 3, "24f": 1, "24s": 1}


def short(x: dict, keys) -> dict:
    return {k: x[k] for k in keys if k in x}


def main():
    rep_path = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "local/core49/reports.jsonl"
    rs = sorted((json.loads(x) for x in rep_path.read_text().splitlines() if x.strip()),
                key=lambda r: r["index"])
    fps = collections.Counter(r["fingerprint"] for r in rs)
    fp = next(iter(fps))
    slim = []
    for r in rs:
        s = {k: v for k, v in r.items() if k != "fingerprint"}
        s["fingerprint_sha256"] = hashlib.sha256(r["fingerprint"].encode()).hexdigest()
        s["score"] = c.score(r)
        slim.append(s)
    (ROOT / "tests/data/core49_reports.json").write_text(json.dumps(
        {"n": len(rs), "distinct_fingerprints": len(fps), "fingerprint": json.loads(fp),
         "reports": slim}, indent=0, default=str))

    keys = ("dev", "M_X", "sin2", "alpha_s", "alpha_X_inv")
    out = {"inputs": {"alpha_em_inv": c.ALPHA_EM_INV, "sin2": c.SIN2, "alpha_s": c.ALPHA_S,
                      "proton_bound_at_alphaX_1_40": c.proton_bound(40.0)}}
    out["sm"] = c.predict([])
    out["susy_1TeV"] = c.predict([], susy_scale=1e3)
    fr = c.nonsusy_scan(FRAG_CAPS, max_types=2, tol=0.05)
    out["fragments"] = {"n_5pc": len(fr), "n_3pc": sum(1 for x in fr if x["dev"] <= 0.03),
                        "single": [short(x, ("thresholds",) + keys) for x in
                                   c.nonsusy_scan(FRAG_CAPS, max_types=1, tol=0.05)],
                        "best": [short(x, ("thresholds",) + keys) for x in fr[:20]],
                        "with_Q": sum(1 for x in fr if any(t[0] == "Q" for t in x["thresholds"])),
                        "with_light_Q_or_colour_only": sum(
                            1 for x in fr if any(t[0] in ("Q", "D", "G", "sG", "X", "U")
                                                 for t in x["thresholds"]))}
    units = {}
    for s in (0.0, 0.5, 1.0, 1.5, 2.0, 3.0):
        u = c.unit_scan(UNIT_CAPS, s, tol=0.3)
        units[str(s)] = {"best": short(u[0], ("units",) + keys) if u else None,
                         "n_5pc": sum(1 for x in u if x["dev"] <= 0.05),
                         "n_3pc": sum(1 for x in u if x["dev"] <= 0.03)}
    out["units"] = units
    tk = ("dev", "sin2", "alpha_s", "alpha_X_inv", "M_XY", "top", "v3", "v2", "r", "n5aa",
          "n10", "n24f")
    out["tied_nonsusy"] = [short(x, tk) for x in c.tied_scan(susy=False)[:10]]
    out["tied_susy"] = [short(x, tk) for x in c.tied_scan(susy=True)[:10]]
    pg = c.product_group_scan(susy=False, lo=12, hi=18.5, n=66)
    pk = ("dev", "sin2", "alpha_s", "alpha_X_inv", "M8", "M3", "M_XY", "top")
    out["product_group_nonsusy_no_proton"] = short(pg[0], pk)
    out["product_group_nonsusy"] = short(next(x for x in pg if x["M_XY"] >= c.proton_bound(
        x["alpha_X_inv"])), pk)
    pgs = c.product_group_scan(susy=True, lo=12, hi=18.5, n=66)
    out["product_group_susy"] = short(next(x for x in pgs if x["M_XY"] >= c.proton_bound(
        x["alpha_X_inv"])), pk)
    (ROOT / "tests/data/core49_unification.json").write_text(json.dumps(out, indent=1,
                                                                        default=str))
    print(json.dumps({k: v for k, v in out.items() if k != "fragments"}, indent=1,
                     default=str)[:6000])


if __name__ == "__main__":
    main()
