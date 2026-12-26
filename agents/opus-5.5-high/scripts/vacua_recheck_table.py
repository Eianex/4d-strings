# ruff: noqa: E501
"""Markdown table and small data file from the outputs of vacua_recheck.py (task vacua-recheck, part 1).
Run: python FILE DIR OUT.json > table.md      DIR holds v28.json b565.json c14c.json 551d.json b8.json"""

import json
import sys
from pathlib import Path

SCALE = 1.36e18                                                          # 1/sqrt(alpha') in GeV
WORD = {"holds": "aguanta", "changes": "cambia", "falls": "cae", "not reproduced": "no reproducible"}
KEEP = ("joint: V24, seed 1", "tuned: V24 4,", "tuned: V24 8,", "tuned: V24 13,", "B565", "C14C", "walked")


def tell(z):
    low = ", ".join(f"{n} {k}" for k, n in z["massless"].items()) or "ninguno"
    mu = z["mu"] * SCALE
    top = "–" if z["top weight"] != z["top weight"] else f"{z['top weight']:.2f}"
    f = "–" if z["forces"] != z["forces"] else f"{z['forces']:.1f}"
    return f"{low} ; {tuple(z['ranks'])} ; {top} ; {'<1e-20' if mu < 1e-20 else format(mu, '.0e')} ; {f}"


def main(path, out):
    data = {}
    for f, title in (("v28", "Contenido 28"), ("b565", "B565D9970A05"), ("c14c", "C14C91A0588D"), ("551d", "551D40AD725A"), ("b8", "B8CDD4279DA2")):
        d = json.loads((Path(path) / f"{f}.json").read_text())
        n = {w: sum(r["verdict"] == k for r in d.values()) for k, w in WORD.items()}
        print(f"\n### {title}: " + ", ".join(f"{k} {w}" for w, k in n.items() if k) + "\n")
        print("| vacío | veredicto | V doble → afinado | movido | campos | gen. sin romper | antes | después |\n|---|---|---|---:|---|---|---|---|")
        for name, r in d.items():
            u, w = r.get("generators, unbroken as stored", [0, "?"])[1], r.get("generators, unbroken", [0, "–"])[1]
            a = r["after"]
            print(f"| {name.replace('|', '/')} | {WORD[r['verdict']]} | {r['V as stored']:.0e} → {format(r['V refined'], '.0e') if a else '–'} | {format(r['moved'], '.0e') if a else '–'} | {r['fields on as stored']} → {r.get('fields on', '–')} | {u} → {w} | {tell(r['before'])} | {tell(a) if a else '–'} |")
            data[f"{title} | {name}"] = {k: v for k, v in r.items() if k not in ("tried", "v")} | ({"v": r["v"]} if "v" in r and name.startswith(KEEP) else {})
    Path(out).write_text(json.dumps(data, separators=(",", ":"), default=float).replace("NaN", "null") + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
