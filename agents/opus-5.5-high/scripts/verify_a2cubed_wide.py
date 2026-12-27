# ruff: noqa: E501
"""Checks of the compiled index of a2cubed_wide_index.cs (task a2cubed-wide).

Per case with input: `count` random level-matched (h, s) and their images under the four symmetries used to identify models.
1. Compiled net charges = a2cubed_index.py, charge by charge, three torsions.
2. The images have the same set of three net spectra (up to a total conjugation; for a glue shift charges do not move).
3. The known three-family definitions of a2cubed that belong to these cases, also charge by charge.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE EXE INPUT_DIR DEFINITIONS.json COUNT CASE...
"""

import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import a2cubed_index as ai
import a2cubed_lattices as al
import numpy as np


def read(path):
    out = []
    for line in open(path):
        if line.startswith("model"):
            out.append([])
        else:
            out[-1].append([float(x) for x in line.split()])
    return [np.array(x).reshape(-1, 25) for x in out]


def freeze(d):
    """merged() keeps the charge with first entry > 0: a total conjugation only changes the signs."""
    return min(tuple(sorted(d.items())), tuple(sorted({x: -k for x, k in d.items()}.items())))


def main(exe, folder, defs, count, *cases):
    rng = np.random.default_rng(5)
    known = json.loads(Path(defs).read_text())
    rows = known["models"]
    lats = list(al.cases().values())
    total = Counter()
    for ic in map(int, cases):
        lat = lats[ic]
        models, tags = [], []
        for _ in range(int(count)):
            h, s = ai.random_shifts(lat, rng)
            g = rng.integers(-1, 2, 22) @ lat.Ls @ lat.PI
            c = rng.integers(-1, 2, lat.r) @ lat.I
            for tag, a, b in (("model", h, s), ("h glue", h + g, s), ("s glue", h, s + c), ("s -> -s", h, -s), ("inverse", -h, -s)):
                models.append((a, b))
                tags.append(tag)
        for r in rows:
            if r["case"] == ic:
                models.append((np.array(r["432 h"]) / 432, np.array(r["432 s"]) / 432))
                tags.append("known")
        src, dst = Path(folder, "test.txt"), Path(folder, "test.out")
        src.write_text("\n".join(" ".join(f"{432 * x:.9g}" for x in (*a, *b)) for a, b in models) + "\n")
        print(ic, lat.kinds, subprocess.run([str(Path(exe).resolve()), "test", str(Path(folder, f"case{ic}.txt")), str(src), str(dst)], capture_output=True, text=True).stdout.strip(), end=" ")
        base = None
        for (h, s), tag, x in zip(models, tags, read(dst), strict=True):
            mine = [ai.merged(lat, x[:, :22], x[:, 22 + k]) for k in range(3)]
            if tag in ("model", "known"):
                for k in range(3):
                    ref = ai.merged(lat, *ai.Index(lat, h, s, k).net())
                    assert ref == mine[k], (ic, tag, k, len(ref), len(mine[k]))
                    total["equal to the Python index"] += 1
            sets = sorted(map(freeze, mine))
            if tag == "model":
                base = sets
            elif tag != "known":
                total[tag + (" same" if sets == base else " DIFFERENT")] += 1
        print(dict(total), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
