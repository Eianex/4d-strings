# ruff: noqa: E501
"""m_S and tan beta of B8CDD4279DA2 from m_t and m_h with y_t(M_s) = 2^(1/3) g_2 (task b8-hidden, point 4).

Same programme as a2cubed_two_loops_higgs.py (matching of arXiv:1407.4081); only the content, thresholds, Yukawa coupling and force fits change.
Family a: only one d and one Q pair below M_s. Family b: one mass for each of the five types, ends of the window (g_st <= 1.5) of x and of each mass.
Run: python FILE OUT.json
"""

import sys

import a2cubed_two_loops_higgs as h
import numpy as np
from a2cubed_two_loops_heavy import Heavy
from b8_forces import CONTENT, DELTA, XMIN
from b8_thresholds import guard

FL = {"d": 2.5e3, "Q": 2.5e3, "u": 2.5e3}


def points(ms):
    m = Heavy(ms, content={"d": 1, "Q": 1}, delta=DELTA, floors=FL)
    m.xmin = XMIN
    v, z = m.solve()
    out = [("a", m, z, v)]
    m = Heavy(ms, content=CONTENT, delta=DELTA, floors=FL)
    m.xmin = XMIN
    v, z = m.solve()
    if v < 1e-3:
        for c in np.eye(2 + len(CONTENT)):
            for s in (1, -1):
                q = m.solve(s * c, z)
                if q and c[1] == 0:
                    out.append(("b", m, q[1], 0.0))
    print(f"m_S {ms:.1e}: {len(out)} fits, miss of a {out[0][3]:.3f}", flush=True)
    return out


if __name__ == "__main__":
    guard(119)
    h.Y, h.GRID, h.points = 2 ** (1 / 3), 10 ** np.arange(3, 13.1, 1.0), points
    h.main(sys.argv[1])
