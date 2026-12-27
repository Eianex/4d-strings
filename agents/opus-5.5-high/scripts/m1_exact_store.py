# ruff: noqa: E501
r"""Stores what the report of task m1-exact uses: data/m1_exact_vacuum.json (the zero of the 35-vev set in 70 digits, every term of F to degree 10 and the late ones) and data/m1_exact_tables.json (parts, late equations, zeros by set, physics).
Run: python FILE LABELS.pkl FIELDS.pkl CACHE.json DIRECTORY KEY DRAW LIMIT      DIRECTORY: outputs of m1_exact_parts, _cubic, _high, _full, _robust and _physics
"""

import json
import sys
from pathlib import Path

import m1_exact_full as fu
import m1_exact_zeros as ez
import m1_m4_vacuum as mv
import mpmath as mp
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"


def main(labels, fields, cache, folder, key, draw, tag):
    f = Path(folder)
    rd = lambda n: json.loads((f / n).read_text()) if (f / n).exists() else None  # noqa: E731
    hi = rd("h2.json")[key]
    r = next(z for z in rd("ten.json") if z["draw"] == int(draw) and z["limit"] == float(tag))
    v = np.array(r["vevs"])
    p = ez.problem(labels, fields, cache, hi["names"], int(draw), 10)
    fu.full(p, hi["late equations"], int(draw))
    fu.drop(p, "4.2")
    V, y = p.sharp(np.r_[v[:, 0], v[:, 1]])
    out = {"model": "551D40AD725A", "names": hi["names"], "draw": int(draw), "V": mp.nstr(V, 4), "vevs": [[float(a), float(b)] for a, b in zip(y[: p.t.n], y[p.t.n :], strict=True)], "check": mv.export(p, p.last)}
    known = {(z["F of"], *sorted(z["vevs"])): z["r"] for z in rd("m4data/m4_exact_coefficients_M1.json")["rows"]}
    c, hit = p.t.c.name, []
    for i in range(len(p.k)):
        w = (c[p.f[i]], *sorted(c[p.t.on[j]] for j in np.repeat(np.arange(p.t.n), p.e[i].astype(int))))
        if w in known and p.k[i] > 4:
            hit.append([" ".join(w), known[w], bool(p.known[i])])
    out["terms of degree 5 and more calculated by m4-exact"] = hit
    (DATA / "m1_exact_vacuum.json").write_text(json.dumps(out) + "\n")
    keep = ("names", "ranks by classes", "allowed by classes", "least vevs of the first Yukawa", "least vevs of the last mass", "excess to every degree", "equations", "equations to every degree")
    parts = rd("parts.json")
    cub = rd("cubic.json")
    t = {"parts": {"counts": parts["counts"], "rows": [{k: z[k] for k in keep} for z in parts["parts"]]}, "cubic top": {k: v for k, v in cub.items() if k != "parts"} | {"parts": len(cub["parts"])}, "late equations": {}, "zeros": {}, "independence": rd("r3.json"), "physics": {}, "zeros of the 35-vev set to degree 10": [{k: v for k, v in z.items() if k != "vevs"} for z in rd("ten.json")], "one equation left out": rd("rel.json")}
    for k, z in (rd("h1.json") | rd("h2.json")).items():
        t["late equations"][k] = {"names": z["names"], "equations to degree 8": z["equations to degree 8"], "small vevs possible with all the equations": z["small vevs possible with all the equations"], "late": {a: [b.get("first term, vevs"), b.get("X0"), b["search"]] for a, b in z["late equations"].items()}}
    for g in ("full_*.json", "b_*.json", "c*.json"):
        for n in sorted(f.glob(g)):
            z = rd(n.name)
            if "draws" in z:
                t["zeros"].setdefault(z["key"], {})[n.stem.split("_")[0]] = [{k: (w if not isinstance(w, dict) else {a: w[a] for a in ("V", "largest vev", "degree 5 and more over degree 3 and 4", "sum of |terms of F| by degree", "without mass", "Yukawas")}) for k, w in q.items()} for q in z["draws"]]
    for n in sorted(f.glob("p*_*.json")) + [f / "p1.json", f / "p37.json", f / "pten.json"]:
        z = rd(n.name)
        if z and "draws" in z:
            t["physics"][n.stem] = {"key": z["key"], "draws": z["draws"], "couplings by classes": z["couplings by classes, least number of vevs"]}
    (DATA / "m1_exact_tables.json").write_text(json.dumps(t) + "\n")
    print(mp.nstr(V, 4), hit, {k: len(v) if hasattr(v, "__len__") else v for k, v in t.items()})


if __name__ == "__main__":
    main(*sys.argv[1:])
