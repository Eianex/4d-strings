"""Exact engine on stored models with an extra shift of order 3 (R6324, R6328, task sixa-exchange).

verify_sixa_delta.py builds only quotients of order 2. Here the model is built with
e6_z6i_models.orbifold, which takes any order, and the left-handed fermions of each sector are
compared charge by charge with the lattice index. Rows: "extra shift of order 3" of
data/e6_sixa.json, the ones with equal net numbers. Right twist Z6-I.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [ROW ...]    (1 minute each)
"""

import json
import sys
import time
from pathlib import Path

import e6_z6i_models as mo

from strings4d import front_a3 as fa

DATA = Path(__file__).resolve().parents[1] / "data/e6_sixa.json"


def main(*rows):
    data = json.loads(DATA.read_text())["extra shift of order 3"][
        "equal numbers of Q, u, d, L, e and nothing else"]
    for r in data:
        if str(r["row"]) not in (rows or ("16", "83", "409")):
            continue
        t0 = time.time()
        orb = mo.orbifold(r)
        print(json.dumps({
            "row": r["row"], "group": r["group"], "families": r["net"][0][1],
            "engine minus lattice index by sector": mo.engine(r),
            "N": str(fa.supersymmetries(orb, fa.spectrum(orb))), "tachyons": fa.tachyons(orb)}),
              round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
