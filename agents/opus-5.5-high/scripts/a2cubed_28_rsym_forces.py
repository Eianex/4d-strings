# ruff: noqa: E501
"""One-loop forces with the spectrum of a vacuum of a2cubed_28_rsym_vacua.json: pairs with a mass in the vacuum keep it,
pairs that the R symmetry keeps massless sit at M = r m_S (their mass comes from supersymmetry breaking), r common.
With "table" instead of names: every number of light pairs, all at one common mass m_S, the others at M_s.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [NAME ... | table]
"""

import itertools
import json
import sys
from math import log, pi

import a2cubed_28_challenge_forces as fo
import a2cubed_28_challenge_rules as ru
import e6_dot_three_forces as f
import numpy as np

STEP = {"d": (1, 0, 2 / 3), "e": (0, 0, 2), "L": (0, 1, 1), "six": (5, 0, 4 / 3), "W3": (0, 2, 0)}


def spectrum(rec):
    """{type: masses / M_s, 0 = massless}. The ten colour rows are 9 triplet pairs and one part of the sextet."""
    d = list(rec["D d"])
    if min(rec["six"]) == 0:
        d.remove(min(d))
    else:
        d.remove(min(d, key=lambda x: abs(log(max(x, 1e-300) / rec["six"][0]))))
    hh = sorted(rec["H H"])[1:]                                      # the light Higgs pair itself is in SUSY of `fo`
    return {"d": d, "e": rec["E e"], "L": hh + list(rec["h l"]), "six": rec["six"], "W3": rec["W3"]}


def miss(sp, ratio=1.0, tiny=1e-13):
    """(least largest miss in 1/alpha, log10 m_S, x)."""
    best = (99, 0, 0)
    for x in np.arange(3, 30, 0.25):
        ms = f.ms(x)
        for y in np.arange(3, log(ms) / log(10), 0.1):
            soft = min(ratio * 10**y / ms, 1)
            t = sum(np.array(STEP[k]) * -log(max(z, soft) if z < tiny or z < soft else min(z, 1)) for k, v in sp.items() for z in v) / 2 / pi
            r = np.abs(fo.target(x, 10**y) - t).max()
            if r < best[0]:
                best = float(r), float(y), float(x)
    return best


def table():
    """Best miss for every (sextet, W3, d, e, L) kept light at the common superpartner mass."""
    ys, xs = np.linspace(3, 17, 141), np.arange(3, 30, 0.25)
    t = np.array([[fo.target(x, min(10**y, f.ms(x))) for y in ys] for x in xs])
    run = np.array([[max(log(f.ms(x) / 10**y), 0) / 2 / pi for y in ys] for x in xs])
    res = []
    for n in itertools.product((0, 1), (0, 1), range(10), range(8), range(9)):
        six, w3, nd, ne, nl = n
        b = np.array([nd + 5 * six, nl + 2 * w3, 2 / 3 * nd + 2 * ne + nl + 4 / 3 * six])
        r = np.abs(t - run[..., None] * b).max(-1)
        i, j = np.unravel_index(r.argmin(), r.shape)
        res.append((round(float(r[i, j]), 2), *n, round(float(ys[j]), 1), float(xs[i])))
    print("columns: miss, sextet, W3, d, e, L, log10 m_S, x; no extras:", next(r for r in res if not any(r[1:6])))
    for lo, hi in ((8, 10), (10, 12), (12, 14)):
        print(f"best with {lo} <= log10 m_S < {hi}:", sorted(r for r in res if lo <= r[6] < hi)[:8])
    print("best with a light e pair:", sorted(r for r in res if r[4] and 8 <= r[6] < 12)[:4])


def main(*names):
    if names == ("table",):
        return table()
    d = json.loads((ru.DATA / "a2cubed_28_rsym_vacua.json").read_text())
    for n in names or d:
        for rec in d[n]["draws"]:
            if "D d" not in rec:
                continue
            sp = spectrum(rec)
            print(n, "massless", {k: sum(z < 1e-13 for z in v) for k, v in sp.items()}, "sum of -log10 of the others",
                  {k: round(-sum(log(z) for z in v if z >= 1e-13) / log(10), 1) for k, v in sp.items()},
                  "| (miss, log10 m_S, x) for M/m_S = 0.1, 1, 10:", [tuple(round(z, 2) for z in miss(sp, r)) for r in (.1, 1, 10)])


if __name__ == "__main__":
    main(*sys.argv[1:])
