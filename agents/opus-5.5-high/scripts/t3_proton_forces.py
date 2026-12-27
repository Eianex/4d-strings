# ruff: noqa: E501, E731
"""Two-loop forces, with all K pairs at one common scale (one chosen number), of every content found by t3_proton_scan.py without renormalisable proton decay (task t3-proton).

Same conventions as t3_small_forces.py: partners at 3 TeV, k_Y = 5/3, no string thresholds, one Higgs pair light and the other L pairs with the K pairs.
Run: python FILE OUT.json SCAN.json ...
"""

import json
import sys
from pathlib import Path

from t3_proton_rules import dangerous
from t3_small_forces import MS, forces


def best(x):
    """(miss, scale) with the smallest miss, scale from 3 TeV to 1e17 GeV, or None."""
    f = lambda p, n: forces([(10**p, x)], steps=n)
    grid = [3.4771 + 0.5 * k for k in range(28)]
    r = [(q[0], p) for p in grid if (q := f(p, 12))]
    if not r:
        return None
    m, p = min(r)
    for h in (0.25, 0.12, 0.06):
        r = [(q[0], y) for y in (p - h, p, p + h) if 10**y >= MS * 0.99 and (q := f(y, 12))]
        m, p = min(r) if r else (m, p)
    return [round(m, 2), float(f"{10**p:.1e}")]


if __name__ == "__main__":
    out = {}
    for path in sys.argv[2:]:
        for r in json.loads(Path(path).read_text()):
            if not any(not dangerous(y["ops"]) and y["up"][0] for y in r["rules"]):
                continue
            k = json.dumps(r["content"])
            if k in out:
                continue
            c = {{"D": "n"}.get(a, a): b for a, b in r["content"].items()}
            c["L"] = c.get("L", 1) - 1
            out[k] = best({a: b for a, b in c.items() if b})
            print(k, out[k], flush=True)
            Path(sys.argv[1]).write_text(json.dumps(out, indent=1))
