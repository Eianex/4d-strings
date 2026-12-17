"""R835: the minimal vacuum of the 160 three-family core-47 variants (notes/core-48.md).

Usage: python scripts/core48_variants.py IN.jsonl OUT.jsonl
  IN: the w2sw2 stage of scripts/core47_scan.py (local/core47/w2sw2.jsonl). For every model with
  a diagonal SU(5)_2 of 3 net families, no net 15 and no other chiral irrep, runs
  core_fortyeight.minimal_vacuum_report (Phi, Phibar and the Cartan-level FI singlets; F-terms,
  vector-like mass rank, renormalisable up-type couplings and the o/n degeneracy). Resumable,
  one process.

Author: opus-5.5-high (2026-12-17), #130.
"""

from __future__ import annotations

import json
import sys
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_fortyeight as m  # noqa: E402
from strings4d import core_fortyseven as c  # noqa: E402

F = Fraction


def main():
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    done = set()
    if out.exists():
        done = {json.loads(x)["key"] for x in out.read_text().splitlines() if x.strip()}
    rows = [json.loads(x) for x in src.read_text().splitlines() if x.strip()]
    cands = [r for r in rows if r.get("anomaly_free") and c.is_candidate(r)]
    print(f"{len(cands)} three-family candidates", flush=True)
    with out.open("a") as fh:
        for r in cands:
            if r["key"] in done:
                continue
            t = time.time()
            V, W, W5, W6 = (tuple(F(x) for x in r[k]) for k in ("V", "W", "W5", "W6"))
            model = c.Model(V, W, W5, W6)
            (ia, sa), (ib, _) = r["blocks"]
            dd = next(d for d in r["diags"] if abs(d["fam"]) == 3 and d["n15"] == 0
                      and not d["other"])
            d = c.Diagonal(ia[:5], ib[:5], sa[:5], tuple(dd["t"]))
            try:
                rep = m.minimal_vacuum_report(model, d, dmax=3)
                rep["error"] = None
            except Exception as e:  # noqa: BLE001
                rep = {"error": repr(e)}
            rep.update({"key": r["key"], "V": r["V"], "group": r["group"], "fam": dd["fam"],
                        "seconds": round(time.time() - t, 1)})
            fh.write(json.dumps(rep) + "\n")
            fh.flush()
            c.clear_caches()
            m.clear_caches()
            print(rep.get("light_pairs"), rep.get("up_degenerate_o_n"), rep["seconds"],
                  flush=True)


if __name__ == "__main__":
    main()
