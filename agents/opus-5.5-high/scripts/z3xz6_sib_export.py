"""Field data of the best two models of z3xz6-siblings, in the format of z3xz6_check_fields.json,
and the table of all the (model, hypercharge) pairs of the task.

`fields`  data/z3xz6_sib_fields.json: A6 with (torsion 1, lift 2) = "A6_t1_l2" and A6 itself = "A6",
          and A8 with (torsion 2, lift 1) = "A8_t2_l1" (candidate 8 of the author's sample, case A),
          by the exporter of z3xz6_check_export.py, plus the largest and a small D-flat set of each
          with exact |v|^2 (units c of sum |v|^2 q = - c Tr q, q in the units of `charge`).
(`fields TABLE`; A8 needs Z3XZ6_SAMPLE, see z3xz6_sib_spectra.py.)
`table TABLE FLAT`  data/z3xz6_siblings.json.
Run: PYTHONPATH=CHECK_SCRIPTS python FILE MODE ...
"""

import json
import sys
from pathlib import Path

import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_export as ex
import z3xz6_check_flat as fl
import z3xz6_check_orders as zo
import z3xz6_check_spectrum as z
import z3xz6_sib_deep as dp
import z3xz6_sib_spectra as sp

DATA = Path(__file__).parents[1] / "data"
FRAC = ["(1, 0, 0, -1)", "(0, 0, 1, 0)", "(0, 0, 0, 3)"]


def small(x, start, frac, seeds=4):
    """Fields removed while D = 0 is solvable, only the Standard Model is left and every fractional
    pair keeps full rank with k <= 4."""
    best = None
    for seed in range(seeds):
        idx = list(start)
        for i in np.random.default_rng(seed).permutation(start):
            t = [j for j in idx if j != i]
            m, _ = x.feasible(t)
            if m is None or m < 1e-6 or x.unbroken(t) != (4, 8):
                continue
            if x.full(t, 4, frac):
                idx = t
        print("  seed", seed, len(idx), flush=True)
        if best is None or len(idx) < len(best):
            best = idx
    return best


def fields(path):
    rows = json.loads(Path(path).read_text(encoding="utf8"))
    row = dict(sp.rows())["A6"]
    ref = z.stored("A6")["row"]
    assert row["216 h"] == ref["216 h"] and row["216 s"] == ref["216 s"]
    new = next(r for r in rows if r["model"] == ["A8", 2, 1])
    a8 = dict(sp.rows())["A8"]
    a8 = {**a8, "Y": new["Y"], "a, b, w": [(np.array(c) / 2).tolist() for c in new["co"]]}
    assert a8["216 delta"] is None and new["charge unit"] == 6
    z.stored = lambda name: {"row": a8 if name.startswith("A8") else ref}
    ct.CHOICE.update({"A6": (0, 0), "A6_t1_l2": (1, 2), "A8_t2_l1": (2, 1)})
    search = zo.Search
    zo.Search = lambda f, s, k: search(f, s, 5 if k == 6 else k)
    old = json.loads((z.HERE / "data/z3xz6_check_fields.json").read_text(encoding="utf8"))
    out = {k: old[k] for k in ("note", "lift", "rules")}
    out["task"] = (
        "z3xz6-siblings: A6_t1_l2 is the neighbour of A6 with (torsion 1, lift 2), same h, s, "
        "group "
        "and Y; A8_t2_l1 is another model (h, s in `definition`). Ids are those of this file. "
        "`D-flat sets`: components with a vev, |v|^2 exact in "
        "units c > 0 of sum |v|^2 charge = - c Tr charge; both leave exactly SU(3) x SU(2) x U(1)."
    )
    for name in ("A6_t1_l2", "A6", "A8_t2_l1"):
        print(name, flush=True)
        m = ex.model(name)
        m["largest k searched"] = "5; 8 for types with one pair and nothing up to 5"
        x = fl.Flat(name)
        big, y = dp.exact(x, x.largest()[0])
        few, v = dp.exact(x, small(x, big, FRAC + ["(1, 0, 1, 2)"] * (name[:2] == "A8")))
        m["D-flat sets"] = {
            k: {
                "ids": [int(i) for i in a],
                "|v|^2": [str(t) for t in b],
                "left (rank, roots)": x.unbroken(a),
            }
            for k, a, b in (("largest", big, y), ("small", few, v))
        }
        m["D-flat sets"]["small"]["ranks, k <= 4"] = {
            w: {"needed": a, "by k": b} for w, (a, b) in x.ranks(few, 4).items()
        }
        assert x.unbroken(big) == x.unbroken(few) == (4, 8)
        out[name] = m
        print(name, len(m["fields"]), "fields; D-flat sets", len(big), len(few), flush=True)
    p = DATA / "z3xz6_sib_fields.json"
    p.write_text(
        json.dumps(out, separators=(",", ":"), default=int) + "\n", encoding="utf8", newline="\n"
    )
    print(p.stat().st_size)


def table(path, flat, *more):
    rows = json.loads(Path(path).read_text(encoding="utf8"))
    src = dict(sp.rows())
    keep = [
        "model",
        "group",
        "levels",
        "kY",
        "index",
        "frame",
        "Y",
        "pairs",
        "charge unit",
        "fractional",
        "extras",
        "singlets",
        "fields in the set",
        "ranks",
        "top",
        "fails",
        "forces",
        "hidden group left",
        "co",
    ]
    out = {
        "note": "Task z3xz6-siblings. model = [row of z3xz6.json, torsion, lift]; pairs in "
        "(l1, l2, 2T, unit x Y), unit = `charge unit`; Y in the 18 coordinates of z3xz6.json.",
        "h, s": {
            n: {"case": r["case"], "216 h": r["216 h"], "216 s": r["216 s"]}
            for n, r in src.items()
            if any(t["model"][0] == n for t in rows)
        },
        "rows": [{k: r[k] for k in keep if k in r} for r in rows],
        "failed the U(1) part of test 2": [
            {k: r[k] for k in ("model", "kY", "result", "farkas", "U(1)s left") if k in r}
            for t in open(flat, encoding="utf8")
            for r in [json.loads(t)]
            if r["result"] != "yes"
        ],
    }
    for r in out["rows"]:
        r["Y"] = [round(t, 10) for t in r["Y"]]
    if more:
        out["extra"] = json.loads(Path(more[0]).read_text(encoding="utf8"))
    p = DATA / "z3xz6_siblings.json"
    p.write_text(json.dumps(out, separators=(",", ":")) + "\n", encoding="utf8", newline="\n")
    print(p.stat().st_size)


if __name__ == "__main__":
    {"fields": fields, "table": table}[sys.argv[1]](*sys.argv[2:])
