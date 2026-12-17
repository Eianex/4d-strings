"""R854-R855: collect the core-50 scan (scripts/core50_scan.py, plus the core-47 stage w3w2b),
compare every three-family model with P47 and write tests/data/core50_scan.json.

Usage: python scripts/core50_analyze.py DIR W3W2B.jsonl [WORKERS]
  DIR: the core50_scan output directory; W3W2B.jsonl: core-47 stage w3w2b (scripts/core47_scan.py).
For each three-family model (core_fortyseven.is_candidate): core-49 fingerprint (sha256), whether
it equals P47's, the extended column class and, for new fingerprints, the full core-49 report
(criteria (a)-(e), group, k_Y).

Author: opus-5.5-high (2026-12-17), #130.
"""

from __future__ import annotations

import hashlib
import json
import multiprocessing as mp
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_fifty as c50  # noqa: E402
from strings4d import core_fortynine as c49  # noqa: E402
from strings4d import core_fortyseven as c47  # noqa: E402

STAGES = ["shifts", "w3", "w2s", "w2sw2full", "w2s2s", "w3w2full", "w3w2s", "w3w2s2s",
          "g_w3", "g_w2s", "g_w2sw2full", "g_w2s2s", "g_w3w2full", "g_w3w2s", "g_w3w2s2s"]
P47_SHA = json.loads((ROOT / "tests/data/core49_reports.json").read_text())["reports"][0][
    "fingerprint_sha256"]


def three_family_diags(r):
    return [d for d in r.get("diags", []) if abs(d["fam"]) == 3]


def analyse(rec):
    m = c47.Model(*(tuple(c47.Fr(x) for x in rec[k]) for k in ("V", "W", "W5", "W6")))
    bl = [(tuple(b[0]), tuple(b[1])) for b in rec["blocks"]]
    ds = [d for d in c47.diag_candidates(m, bl)
          if list(d.t) in [x["t"] for x in rec["diags"] if abs(x["fam"]) == 3]]
    out = {"key": rec["key"], "fam": [x["fam"] for x in three_family_diags(rec)]}
    d = ds[0]
    fp = c50.fingerprint(m, d)
    out["fingerprint_sha256"] = hashlib.sha256(fp.encode()).hexdigest()
    out["is_p47"] = out["fingerprint_sha256"] == P47_SHA
    out["column_class"] = list(c50.column_class(rec))
    out["group"] = c47.group_name(m)
    c47.clear_caches()
    return out


def main():
    d, w3w2b = Path(sys.argv[1]), Path(sys.argv[2])
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    summary, hits = {}, []
    files = [(s, d / f"{s}.jsonl") for s in STAGES] + [("core47_w3w2b", w3w2b)]
    for s, p in files:
        if not p.exists():
            summary[s] = None
            continue
        rows = c50.load_jsonl(p)
        summary[s] = c50.stage_summary(rows)
        for r in rows:
            if c47.is_candidate(r):
                hits.append(r | {"stage": s})
            elif three_family_diags(r):
                summary[s].setdefault("three_family_rejected", Counter())
                for x in three_family_diags(r):
                    why = "n15" if x["n15"] else "other" if x["other"] else "?"
                    summary[s]["three_family_rejected"][why] += 1
    with mp.Pool(workers) as pool:
        res = pool.map(analyse, hits, chunksize=2)
    for r, a in zip(hits, res, strict=True):
        a["stage"] = r["stage"]
        a["V"], a["W"], a["W5"], a["W6"] = r["V"], r["W"], r["W5"], r["W6"]
        a["blocks"] = r["blocks"]
    new = {a["fingerprint_sha256"] for a in res if not a["is_p47"]}
    reports = {}
    c49.fingerprint = c50.fingerprint        # hidden group may be other than SU(3)
    for sha in sorted(new):
        same = [x for x in res if x["fingerprint_sha256"] == sha]
        a = same[0]
        rec = {k: a[k] for k in ("V", "W", "W5", "W6", "blocks")}
        rep = c49.variant_report(rec)
        rep.pop("fingerprint")
        m, dg = c49.model_of(rec)
        u1 = c47.u1_anomaly_check(m)
        rep["n_models"] = len(same)
        rep["stages"] = dict(Counter(x["stage"] for x in same))
        rep["representative"] = {k: a[k] for k in ("V", "W", "W5", "W6")}
        rep["n_u1"] = u1["n_u1"]
        rep["gs_max_violation"] = u1["max_violation"]
        rep["gs_universal_ratio"] = sorted({round(x, 6) for x in u1["mixed_T_over_dim"] if x})
        rep["sm_index_weights_agree"] = dict(c47.sm_from_weights(m, dg)) == dict(
            c47.sm_index(m, dg))
        c47.clear_caches()
        ms = rep["masses"]["5+5b"]
        n5ab = ms["rank_any"]
        n5aa = min(ms["n_5"], ms["n_5b"]) - n5ab
        n10 = rep["vector_like"]["pairs"]["10+10b"]
        for susy in (False, True):
            best = c50.tied_scan(n5ab, n5aa, n10, susy=susy)[0]
            rep["tied_" + ("susy" if susy else "nonsusy")] = {
                k: best[k] for k in ("dev", "sin2", "alpha_s", "v3", "v2", "M_XY", "n5aa",
                                     "n10", "n24f")}
        reports[sha] = json.loads(json.dumps(rep, default=str))
    p47 = c50.tied_scan(11, 9, 3)[0]
    tied_p47 = {k: p47[k] for k in ("dev", "sin2", "alpha_s")}
    out = {"summary": json.loads(json.dumps(summary, default=dict)),
           "hits": res,
           "n_hits": len(res), "n_p47": sum(a["is_p47"] for a in res),
           "fingerprints": dict(Counter(a["fingerprint_sha256"] for a in res)),
           "column_classes": len({json.dumps(a["column_class"]) for a in res}),
           "new_reports": reports, "tied_nonsusy_p47": tied_p47}
    path = ROOT / "tests/data/core50_scan.json"
    path.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps({k: out[k] for k in ("n_hits", "n_p47", "fingerprints", "column_classes")}
                     | {"summary": out["summary"]}, indent=1))


if __name__ == "__main__":
    main()
