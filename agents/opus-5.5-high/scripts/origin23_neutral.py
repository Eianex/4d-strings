"""Integration 46: what is neutral in the 34 strings of origin23_six.json.

The pair "neutral" stores (scalars, fermions), in that order, per neutral current.  The 11
supersymmetric strings have (0, 4): four neutral FERMIONS, partners of the neutral vectors, and no
neutral scalar.  Only 10 strings have neutral scalars, all twisted.
Run: python origin23_neutral.py   (15 s)
"""

import json
from collections import Counter
from pathlib import Path

import numpy as np
from origin22_half import TOL
from origin23_six import strings


def neutral(M):
    """Numbers of massless states with zero left charge and one left oscillator, by kind."""
    out = Counter()
    for a, states in M.light().items():
        for _, _, r, boson, el, er, _ in states:
            if abs(er) < TOL and el < -0.5:
                vector = np.abs(r[:2]).max() > 0.5
                kind = "fermion" if not boson else "vector" if vector else "scalar"
                out[kind, any(a)] += 1
    return out


def main():
    data = Path(__file__).resolve().parents[1] / "data/origin23_six.json"
    tally = Counter()
    for r, (_, _, _, d, M) in zip(json.loads(data.read_text()), strings(), strict=True):
        n = neutral(M)
        scalars, fermions = (n[k, False] + n[k, True] for k in ("scalar", "fermion"))
        assert np.allclose(d, r["d"], atol=1e-8) and [scalars, fermions] == r["neutral"]
        assert not n["scalar", False]
        tally[r["susy"], scalars, fermions] += 1
    for (susy, scalars, fermions), k in sorted(tally.items()):
        print(k, "strings: susy", susy, "neutral scalars", scalars, "neutral fermions", fermions)


if __name__ == "__main__":
    main()
