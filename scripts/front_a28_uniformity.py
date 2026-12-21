"""Front A-28 (R2223): is the net per family charge the same for every charge of a chiral coset?

Reads the per-coset output of the front-b-29 Z6-I census (scripts/front_b29_z6i_census.py, stage
`cheap`: local/front_b29/m*_cheap.json, one dict {net: number of charges} per chiral coset, from
front_b29.z6i_coset_nets) and writes tests/data/front_a28_uniform.json. Seconds.

    python scripts/front_a28_uniformity.py
"""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "local" / "front_b29"
OUT = ROOT / "tests" / "data" / "front_a28_uniform.json"


def main() -> None:
    models = {m[0]: m for m in json.loads((RAW / "models.json").read_text())}
    sizes, per_d1, nonu, n_models = Counter(), Counter(), [], 0
    for path in sorted(RAW.glob("m*_cheap.json")):
        c = json.loads(path.read_text())
        n_models += 1
        d1 = models[c["model"]][6]
        for key, nets in c["nets"]:
            sizes[len(nets)] += 1
            per_d1[(d1, tuple(sorted(int(v) for v in nets)))] += 1
            if len(nets) > 1:
                nonu.append([c["model"], key, nets])
    out = {"n_models": n_models, "n_cosets": sum(sizes.values()),
           "values_per_coset": {str(k): v for k, v in sorted(sizes.items())},
           "non_uniform": nonu,
           "by_d1": sorted([d1, list(v), n] for (d1, v), n in per_d1.items())}
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(out["n_models"], out["n_cosets"], out["values_per_coset"], len(nonu))


if __name__ == "__main__":
    main()
