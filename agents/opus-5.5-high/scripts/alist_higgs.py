# ruff: noqa: E501
"""m_S and tan beta of the three contents from m_t and m_h (task alist-hidden, point 5).

Same programme as b8_higgs.py (a2cubed_two_loops_higgs.py, matching of arXiv:1407.4081) with own content, thresholds and y_t(M_s) = Y g_2.
Family a: one d and one Q pair below M_s. Family b: one mass for each type, ends of the window with g_st <= 1.5. Both without the broken vectors.
Run: python FILE OUT.json KEY
"""

import json
import sys
from pathlib import Path

import a2cubed_two_loops_higgs as h
import b8_higgs as bh
import numpy as np
from alist_forces import DELTA
from b8_thresholds import guard

CONTENT = {
    "C14C91A0588D": {"d": 5, "L": 4, "e": 6, "Q": 1},
    "36ABA3070535": {"d": 5, "L": 6, "e": 5, "Q": 1},
    "9096D4D703C8": {"d": 6, "L": 3, "e": 6, "Q": 1, "u": 1},
}
YT = {"C14C91A0588D": 2 ** (1 / 6), "36ABA3070535": 2 ** (1 / 6), "9096D4D703C8": 2 ** (1 / 3)}

if __name__ == "__main__":
    guard(119)
    out, key = sys.argv[1:]
    bh.CONTENT, bh.DELTA, bh.FL = CONTENT[key], DELTA[key], {t: 2.5e3 for t in "dQu"}
    h.Y, h.GRID, h.points = YT[key], 10 ** np.arange(3, 13.1, 1.0), bh.points
    h.main(out)
    p = Path(out)
    r = json.loads(p.read_text(encoding="utf8"))
    p.write_text(json.dumps({"key": key, "y_t / g": YT[key], "content": CONTENT[key], **r}, indent=1) + "\n", encoding="utf8", newline="\n")
