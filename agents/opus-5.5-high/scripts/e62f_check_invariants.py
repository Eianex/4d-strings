# ruff: noqa: E501
"""Hidden invariants behind the massless d pairs (task e62f-check): each is a pair of products that cancels, up to a sign, at F = 0."""

import json
from pathlib import Path

D = json.loads((Path(__file__).resolve().parents[1] / "data" / "e62f_check.json").read_text())
PAIRS = {
    "56.5 (103 0)": ("56.5 103.2 0.0", "56.5 103.0 0.1"),
    "(109 103) 70": ("109.3 103.2 70.0", "109.5 103.0 70.0"),
    "(98 51)": ("98.4 51.1", "98.2 51.3"),
    "111 (7 73)": ("111.0 7.2 73.1", "111.0 7.1 73.2"),
    "8 (109 73)": ("8.0 109.5 73.1", "8.0 109.3 73.2"),
}
for k, x in sorted(D.items()):
    if not k.startswith("point") or k.endswith("degree 8"):
        continue
    v = {a: complex(*b) for a, b in x["v"].items()}
    out = []
    for nm, (a, b) in PAIRS.items():
        p = q = 1
        for t in a.split():
            p *= v.get(t, 0)
        for t in b.split():
            q *= v.get(t, 0)
        s = abs(p) + abs(q)
        out.append(f"{nm}: {'off' if s == 0 else f'{min(abs(p + q), abs(p - q)) / s:.0e} of {s:.0e}'}")
    print(k, "|", "; ".join(out))
