"""Integer data of the invariant lattices of det 768 for skeptic_kp.cs (task skeptic, R6443).

For each stored lattice I' (rank 14): LLL-reduced Gram matrix G and, as integers over 6 in that
basis, reduced bases of I' itself, I'*, its 2-part D2 = {v in I'*: 2 v in I'} and its 3-part
D3 = {v in I'*: 3 v in I'}. Only the lattice comes from the older code.
Run: python FILE OUT.txt [B]   (B: the realisation of each type from case B, where there is one)
"""
import json
import sys
from pathlib import Path

import e6_z6i_scan as sc
import numpy as np

from strings4d.front_a3 import _lll
from strings4d.leech import _int_row_reduce

DATA = Path(__file__).parents[1] / "data/e6_z6i_class.json"


def reduced(rows, g):
    """LLL basis (integers over 6) of the lattice spanned by integer rows over 6."""
    h, _, r = _int_row_reduce(np.array(rows).astype(object).tolist())
    b = np.array([[int(x) for x in y] for y in h[:r]])
    u = np.array(_lll((b @ g @ b.T).astype(float)).tolist(), float).round().astype(int)
    assert len(b) == 14
    return u @ b


with open(sys.argv[1], "w") as f:
    types = [t for t in json.loads(DATA.read_text())["invariant lattices"] if t["det"] == 768]
    if "B" in sys.argv[2:]:
        types = [{**t, "case A": None} for t in types if t["case B"]]
    print(len(types), file=f)
    for t in types:
        case, p, c = t["case A"] or t["case B"]
        g = np.round(sc.Lattice(sc.space(case), np.array(c), p).g).astype(int)
        u = np.array(_lll(g.astype(float)).tolist(), float).round().astype(int)
        g = u @ g @ u.T
        assert round(np.linalg.det(g)) == 768 and not (np.diag(g) % 2).any()
        d = np.round(6 * np.linalg.inv(g)).astype(int)                  # rows over 6: I'*
        assert (d @ g == 6 * np.eye(14, dtype=int)).all()
        one = 6 * np.eye(14, dtype=int)
        print(t["type"], file=f)
        for m in (g, reduced(one, g), reduced(np.vstack([d, one]), g),
                  reduced(np.vstack([3 * d, one]), g), reduced(np.vstack([2 * d, one]), g)):
            print(*m.ravel(), file=f)
