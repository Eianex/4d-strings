# ruff: noqa: E501
"""Which degree N of W gives superpartners at 1e10-1e13 GeV (a2cubed-28-susybreak, step 1).

F = c v^(N-1) M^2 with c = 1 and vevs of one size v in units of M. Channels:
  D-term (broken U(1)s, among them the anomalous one)   m^2 = - d|F|^2/d|v|^2 = n F^2/|v|^2, n = 1;
  gravity                                                m = F / (sqrt 3 M_P) = m_3/2 if V = 0 is reached;
  Kaehler terms of the string scale                      m = F / M.
W needed to cancel V in supergravity: |W| = F M_P / sqrt 3.
Run: python FILE
"""

import json
from pathlib import Path

import numpy as np

MP = 2.435e18
SCALES = {"M_s = 5e17": 5e17, "1/sqrt(alpha') = g_st M_P/sqrt 2, g_st = 1": MP / np.sqrt(2)}


def masses(n, v, m):
    f = v ** (n - 1) * m * m
    return {"D": f / (v * m), "gravity": f / np.sqrt(3) / MP, "Kaehler": f / m, "sqrt F": np.sqrt(f)}


def main():
    out = {}
    for name, m in SCALES.items():
        print("\n", name)
        for v in (0.1, 0.15, 0.2, 0.3):
            row = {}
            for ch in ("D", "gravity", "Kaehler"):
                x = {n: masses(n, v, m)[ch] for n in range(3, 30)}
                win = [n for n, y in x.items() if 1e10 <= y <= 1e13]
                near = min(x, key=lambda n: abs(np.log(x[n] / 2.5e11)))
                row[ch] = {"window": [min(win), max(win)] if win else None, "nearest 2.5e11": near, "value": x[near],
                           "N = 6": x[6]}
            out.setdefault(name, {})[v] = row
            print(v, {c: (r["window"], r["nearest 2.5e11"], f"{r['value']:.1e}", f"N=6 {r['N = 6']:.1e}")
                      for c, r in row.items()})
        for ms in (1e11, 3e11, 1e12):
            f = {v: ms * v * m for v in (0.1, 0.2, 0.3)}
            print("m_S", f"{ms:.0e}", {v: f"sqrtF {np.sqrt(x):.1e}  m32 {x / np.sqrt(3) / MP:.1e}  V/M^4 {x * x / m**4:.0e}"
                                     f"  W/M^3 {x * MP / np.sqrt(3) / m**3:.0e}" for v, x in f.items()})
    p = Path(__file__).resolve().parents[1] / "data" / "a2cubed_28_susybreak_scales.json"
    p.write_text(json.dumps(out, indent=1, default=float) + "\n")


if __name__ == "__main__":
    main()
