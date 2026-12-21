"""R582: anatomy of the k_Y = 2 hypercharge of the R474 pair (astra-line18), and its vacuum ledger.

Usage: python scripts/price_budget_r474.py OUT.json

Rebuilds the R474 pair with scripts/astra_line18_floor.setup (about 20 s), takes the stored
hypercharge (tests/data/astra_line18.json, r474_full) and computes with
strings4d.hypercharge_price:

* the projected Gram matrix H of every state class (H = A G^-1 A^T);
* the price of the SM conditions per label (u^c, d^c, e^c, L, Q), of all of them, and a minimal
  subset of conditions that already costs the full k_Y;
* the cheapest triple of colour-weak singlet classes that can carry Y = +1 (three e^c) and of
  antitriplet classes that can carry u^c charge, over all classes;
* the vacuum ledger: for each colour-weak singlet class, the price of the SM conditions plus
  "this field is neutral under Y" (needed for it to take a vev without breaking Y).

Writes tests/data/price_budget_r474.json (H restricted to the SM-target classes, plus results).
Author: opus-5.5-high (seat C, #529), 2026-12-16. Note: notes/price-budget.md.
"""

from __future__ import annotations

import ast
import json
import sys
from fractions import Fraction as Fr
from itertools import combinations
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

from strings4d.hypercharge_price import price_from_h, projected_gram  # noqa: E402


def _load(v):
    return ast.literal_eval(v) if isinstance(v, str) else v


def build():
    import astra_line15_scan as S15
    import astra_line18_floor as F

    import strings4d.three_family_point as tfp
    tfp.SCALE = S15.FINE_SCALE
    from strings4d.three_family_point import charge, dot
    rec = json.loads((ROOT / "tests/data/astra_line18.json").read_text())["r474_full"][0]
    s1, p, pair, sol = (_load(rec[k]) for k in ("s1", "p", "pair", "sol"))
    s = F.setup(s1, p, pair[0], pair[1])
    y = [Fr(v) for v in sol["y"]]
    yv = [charge(w, y) for *_, w in s["cls"]]
    return s, y, yv, 2 * dot(y, y)


def sm_key(c, sign, y):
    """SM label of a class at charge y, or None (exotic or wrong sign)."""
    if c == "E" and abs(y) == 1:
        return "e^c"
    if c == "L" and abs(y) == Fr(1, 2):
        return "L"
    if c == "Q" and sign * y == Fr(1, 6):
        return "Q"
    if c == "D" and sign * y == Fr(1, 3):
        return "d^c"
    if c == "D" and sign * y == Fr(-2, 3):
        return "u^c"
    return None


def main(out: Path) -> dict:
    s, y, yv, ky = build()
    cls = s["cls"]
    h_all = projected_gram(s["forms"], s["gram_q"])

    def pr(idx, extra=()):
        idx = list(idx) + list(extra)
        q = [yv[i] for i in idx[:len(idx) - len(extra)]] + [Fr(0)] * len(extra)
        return price_from_h([[h_all[i][j] for j in idx] for i in idx], q)

    sm = [i for i, (c, sg, _, _) in enumerate(cls) if sm_key(c, sg, yv[i])]
    labels = {i: sm_key(cls[i][0], cls[i][1], yv[i]) for i in sm}
    res: dict = {"k_Y": str(ky), "classes": len(cls), "sm_classes": len(sm)}
    res["price_all_classes"] = str(price_from_h(h_all, yv))
    res["price_sm"] = str(pr(sm))
    res["price_by_label"] = {lab: str(pr([i for i in sm if labels[i] == lab]))
                             for lab in ("e^c", "u^c", "d^c", "L", "Q")}
    res["norms_by_label"] = {lab: sorted({str(h_all[i][i]) for i in sm if labels[i] == lab})
                             for lab in ("e^c", "u^c", "d^c", "L", "Q")}
    full = pr(sm)
    cur = list(sm)
    for i in list(cur):
        t = [j for j in cur if j != i]
        if t and pr(t) == full:
            cur = t
    res["minimal_saturating"] = [[labels[i], str(yv[i])] for i in cur]
    res["minimal_saturating_price"] = str(pr(cur))
    # cheapest triples over all classes (float scan, exact re-evaluation)
    hf = np.array([[float(v) for v in r] for r in h_all])

    def scan(idx, target):
        best = (np.inf, None)
        for t in combinations(idx, 3):
            m = hf[np.ix_(t, t)]
            if abs(np.linalg.det(m)) < 1e-9:
                continue
            q = np.array([float(target(i)) for i in t])
            v = 2 * q @ np.linalg.solve(m, q)
            if v < best[0] - 1e-12:
                best = (v, t)
        t = best[1]
        q = [target(i) for i in t]
        return {"price": str(price_from_h([[h_all[i][j] for j in t] for i in t], q)),
                "gram": [[str(h_all[i][j]) for j in t] for i in t]}
    singlets = [i for i, (c, *_) in enumerate(cls) if c == "E"]
    anti = [i for i, (c, *_) in enumerate(cls) if c == "D"]
    res["cheapest_three_e"] = scan(singlets, lambda i: Fr(1))
    res["cheapest_three_uc"] = scan(anti, lambda i: cls[i][1] * Fr(-2, 3))
    # vacuum ledger over colour-weak singlets
    ledger = []
    for i in singlets:
        if i in labels:
            continue
        c = pr(sm, extra=[i])
        ledger.append({"class": i, "weight_x18": [int(v) for v in cls[i][3]],
                       "y_at_min": str(yv[i]),
                       "price_if_neutral": None if c is None else str(c)})
    res["ledger_counts"] = {
        "singlets_not_sm": len(ledger),
        "neutral_at_min": sum(1 for e in ledger if e["y_at_min"] == "0"),
        "free": sum(1 for e in ledger if e["price_if_neutral"] == str(full)),
        "impossible": sum(1 for e in ledger if e["price_if_neutral"] is None),
    }
    costs = sorted(Fr(e["price_if_neutral"]) for e in ledger
                   if e["price_if_neutral"] not in (None, str(full)))
    res["ledger_extra_prices"] = [str(c) for c in sorted(set(costs))]
    res["free_singlets"] = [{"class": e["class"], "weight_x18": e["weight_x18"]} for e in ledger
                            if e["price_if_neutral"] == str(full)]
    res["weight_note"] = "weight_x18 = 18 x left weight (three_family_point.SCALE = 18)"
    res["sm_index"] = sm
    res["sm_labels"] = [labels[i] for i in sm]
    res["sm_q"] = [str(yv[i]) for i in sm]
    res["sm_h"] = [[str(h_all[i][j]) for j in sm] for i in sm]
    out.write_text(json.dumps(res, indent=1) + "\n")
    return res


if __name__ == "__main__":
    r = main(Path(sys.argv[1]))
    print(json.dumps({k: v for k, v in r.items() if not k.startswith("sm_")}, indent=1))
