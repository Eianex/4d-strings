"""From a tree at 8f51e6cf, with its src and agents/opus-5.5-high/scripts on PYTHONPATH."""

import json
import sys
from pathlib import Path

import numpy as np


def integers(x):
    a = np.rint(x).astype(int)
    assert np.max(abs(a - x), initial=0) < 1e-5
    return a.tolist()


def record(r, p, g, c, w, y, k, h, groups):
    return dict(
        V=r["V"],
        ky=r["kY"],
        p=integers(p * 36),
        g=integers(g * 36),
        vis=integers(np.vstack([c, w]) * 36),
        y30=integers(p @ y * 30),
        k=integers(k * 36),
        h=integers(h * 36),
        groups=[[n, float(v), a.tolist(), b.tolist()] for n, v, a, b in groups],
    )


def export(root):
    from sixth_lattices_tests import model
    from sixth_susy_parity import species

    data = json.loads((root / "agents/opus-5.5-high/data/low_ky_strings.json").read_text())
    for i, r in enumerate(data["parities"]):
        m = model(r["lattice"], r | {"y": np.array(r["y"]), "V": tuple(r["V"])})
        yield i, record(r, m.P, m.g, m.c, m.w, m.Y, m.k, m.h, species(m))


if __name__ == "__main__":
    for i, r in export(Path(sys.argv[1])):
        if i in (0, 5):
            Path(f"m{39 + (i == 5)}.json").write_text(json.dumps(r, separators=(",", ":")) + "\n")
