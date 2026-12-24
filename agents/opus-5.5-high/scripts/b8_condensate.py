# ruff: noqa: E501
"""One hidden SU(2)_1 condensate of B8CDD4279DA2 plus a constant W0 chosen by hand (task b8-hidden, point 1).

W = W0 + P C0 exp(-4 pi^2 S), K = -ln(S + Sbar), x = 4 pi Re S, C0 as in a2cubed_dilaton_race.py, P = root of the product of the hidden masses over M_s (at most 1).
D_S W = 0 gives W0 = -P C0 e^(-pi x) (1 + 2 pi x), |W| = 2 pi x P C0 e^(-pi x), m_3/2 = |W| / sqrt(2 Re S) M_P. Checked: V on a circle around the point is larger.
The point has V = -3 m_3/2^2 M_P^2 < 0: the lift to zero is not included. Without the Z3 only (with it no hidden SU(2) condenses).
Run: python FILE OUT.json
"""

import json
import sys
from math import exp, pi, sqrt

import numpy as np

C0, MP, A = 2 * 2.5 * 0.216**3 * 2**1.5, 2.435e18, 4 * pi**2


def row(x):
    s = x / 4 / pi
    c = C0 * exp(-pi * x)
    w0 = -c * (1 + 2 * pi * x)

    def v(u):  # in units of c^2
        e = np.exp(-A * (u - s))
        w, d = w0 / c + e, -A * e
        return float((abs(2 * u.real * d - w) ** 2 - 3 * abs(w) ** 2) / 2 / u.real)

    ring = [v(s + 0.002 * complex(np.cos(t), np.sin(t))) for t in np.linspace(0, 2 * pi, 24)]
    m = 2 * pi * x * c / sqrt(2 * s) * MP
    return {"x": x, "W0 / P (M_P^3)": -w0, "m_3/2 / P (GeV)": m, "without W0 (runaway): W / sqrt(2 Re S) / P (GeV)": c / sqrt(2 * s) * MP, "minimum": min(ring) > v(complex(s)),
            "gauge instanton exp(-2 pi x)": exp(-2 * pi * x)}  # fmt: skip


def main(path):
    out = [row(x) for x in (5.6, 6, 7, 8, 9, 10, 11, 12, 13, 14)]
    for r in out:
        print({k: v if isinstance(v, bool) else float(f"{v:.3g}") for k, v in r.items()})
    with open(path, "w", encoding="utf8", newline="\n") as fo:
        json.dump(out, fo, indent=1)
        fo.write("\n")


if __name__ == "__main__":
    main(sys.argv[1])
