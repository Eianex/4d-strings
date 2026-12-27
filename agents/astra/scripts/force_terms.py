"""Export W through degree eight, with local column numbers (class 23)."""

import json
import pickle
import sys
from pathlib import Path


def terms(path):
    # Only use tables generated locally by b565_walk.py.
    with open(path, "rb") as stream:
        d = pickle.load(stream)
    assert d["key"] == "B565D9970A05" and d["line"] == 23 and d["kw"] >= 8
    rows = d["pos"][d["ten"] == d["names"].index("W")]
    return d["ids"].tolist(), sorted(
        sorted(map(int, x[x < d["n"]])) for x in rows if (x < d["n"]).sum() <= 8
    )


if __name__ == "__main__":
    ids, old = terms(sys.argv[1])
    ids2, new = terms(sys.argv[2])
    assert ids == ids2
    delta = set(map(tuple, new)) - set(map(tuple, old))
    assert len(old) + len(delta) == len(new)
    with open(sys.argv[2], "rb") as stream:
        d = pickle.load(stream)
    masses = {
        name: [list(map(int, x[x < d["n"]])) for x in d["pos"][d["ten"] == d["names"].index(name)]]
        for name in ("MW3", "Moctet")
    }
    target = Path(__file__).resolve().parents[1] / "force_terms.json"
    target.write_text(
        json.dumps(dict(ids=ids, old=old, added=sorted(delta), masses=masses)).replace(
            "], [", "],\n["
        )
        + "\n"
    )
