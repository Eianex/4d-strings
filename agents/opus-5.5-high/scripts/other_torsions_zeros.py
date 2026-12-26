# ruff: noqa: E501
"""Zeros of F = D = 0 with drawn W to degree 8 for the new models of task other-torsions: allorders_labels, e62f_set_rules and wide2_chosen, their files unchanged.

Run, in the repository:  python FILE defs DEFS.json OUT.json NAME,..               one entry per model (NAME:ORDER:TORSION), key NAME-ORDER-TORSION
                         python FILE labels OUT.json KEY WORKDIR                    WORKDIR/KEY.pkl
                         python FILE chars WORKDIR FILTERS.json KEY                 characters with D = 0 and the light cubic top, one of each class, Z3 first
                         python FILE zeros WORKDIR KEY CHAR,.. SEEDS SECONDS RESULT.jsonl
"""

import json
import os
import pickle
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def defs(src, out, names):
    d = {m["key"]: m for m in json.loads(Path(src).read_text(encoding="utf8"))["models"]}
    ms = []
    for n in names.split(","):
        k, o, t = n.split(":")
        ms.append(d[k] | {"key": n.replace(":", "-"), "case": str(d[k]["case"]), "order": int(o), "torsion": int(t)})
    Path(out).write_text(json.dumps({"models": ms}), encoding="utf8")


def labels(src, key, work):
    import allorders_labels as al
    m = next(x for x in json.loads(Path(src).read_text(encoding="utf8"))["models"] if x["key"] == key)
    al.model = lambda k: m
    al.main(key, f"{work}/{key}.pkl")


def chars(work, filters, key):
    d = pickle.load(open(f"{work}/{key}.pkl", "rb"))
    r = json.loads(Path(filters).read_text(encoding="utf8"))[key.replace("-", ":")]
    good = {(n, tuple(c)) for n, s in r["symmetries"].items() for z, x in s.items() if z.startswith("D = 0") and ", top" in z for c in x.get("chi", [])}
    out = {}
    for i, c in enumerate(d["chars"]):
        if (c["symmetry"], tuple(c["chi"])) in good:
            out.setdefault(c["class"], (c["order"] != 3, -c["invariant"], i, c["symmetry"], c["net N"]))
    for z in sorted(out.values()):
        print(z[2], z[3], "net N", z[4], "fields", -z[1])


def safe(*args):
    """wide2_chosen.zeros; a start whose descent breaks down in the linear algebra counts as a start without zero."""
    import numpy as np
    import wide2_chosen as wc
    solve = wc.System.solve

    def guarded(self, *a, **k):
        try:
            return solve(self, *a, **k)
        except np.linalg.LinAlgError:
            return None
    wc.System.solve = guarded
    wc.zeros(*args)


def zeros(work, key, which, seeds, seconds, out):
    env = {**os.environ, "ALLORDERS_NOTOP": "1", "E62F_MB": "1500"}  # the 195 MB stop of the other machine is too small for a hidden SU(4)
    for ch in which.split(","):
        t = f"{work}/{key}.t{ch}.pkl"
        with open(f"{work}/{key}.log", "a", encoding="utf8") as log:
            if not Path(t).exists():
                try:
                    subprocess.run([sys.executable, HERE / "e62f_set_rules.py", f"{work}/{key}.pkl", ch, t, "8", "7", "8"], stdout=log, stderr=subprocess.STDOUT, env=env, timeout=1200, check=False)
                except subprocess.TimeoutExpired:
                    print(key, ch, "term lists: time", flush=True)
                    continue
            r = subprocess.run([sys.executable, __file__, "safe", f"{work}/{key}.pkl", t, ch, "8", seeds, "100000", seconds, out], stdout=log, stderr=subprocess.STDOUT, env=env, check=False)
        print(key, ch, "return", r.returncode, flush=True)


if __name__ == "__main__":
    {"defs": defs, "labels": labels, "chars": chars, "zeros": zeros, "safe": safe}[sys.argv[1]](*sys.argv[2:])
