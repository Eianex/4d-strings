"""Charge by charge (14 charges) comparison of my spectra with the index of the author.

Run after the spectra of z3xz6_check.json were pushed. Needs z3xz6_index.py, z3xz6_adjoint.py of
opus-5.5-high/local-z3xz6 @ fb2721fb in the path.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;EXTRA python FILE
"""

import sys
from collections import Counter

import numpy as np
import z3xz6_adjoint as za
import z3xz6_check_content as ct
import z3xz6_check_spectrum as z


def main():
    sp = z.data()["spectra"]
    for name in ("A6", "B10", "A35"):
        m = za.model(z.stored(name)["row"])
        q, n = m.left_handed()
        a = np.array(sp[name]["fermions"])
        v = np.array(sp[name]["vectors"])
        mine = Counter()
        for x, s in ((a, 1), (v, -1)):
            p = np.hstack([x[:, 7:13], x[:, 7:25]])
            for y, k in zip(np.round(ct.embed(p), 4) + 0.0, x[:, 2], strict=True):
                mine[tuple(y)] += s * int(k)
        theirs = Counter()
        for y, k in zip(np.round(q, 4) + 0.0, n, strict=True):
            theirs[tuple(y)] += float(k)
        for sign in (1, -1):
            t = {tuple(np.array(k) * sign + 0.0): c for k, c in theirs.items()}
            keys = set(t) | {k for k, c in mine.items() if c}
            d = sum(abs(t.get(k, 0) - mine.get(k, 0)) for k in keys)
            print(
                name,
                "left-handed",
                sum(t.values()),
                sum(mine.values()),
                "different charges",
                len(t),
                "orientation",
                sign,
                "| sum of |differences|",
                round(d, 6),
            )
        r, neutral = m.vectors()
        w = ct.embed(np.hstack([v[:, 7:13], v[:, 7:25]]))
        miss = [np.abs(w - x).max(1).min() > 1e-4 for x in r]
        print("   vectors", len(r), len(v), "not in mine", sum(miss), "neutral", neutral)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf8")
    main()
