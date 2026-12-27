# ruff: noqa: E501
"""A content that has no term lists yet (task wide2-chosen): labels, term lists of a few characters, zeros. One process at a time.

Characters: one for each class of allorders_labels.py whose Cartan part of D = 0 has a solution and with at most 62 invariant fields, most invariant fields first, at most
COUNT of them. The cubic top is not asked (ALLORDERS_NOTOP=1): it is one of the 13 checks, not a filter.
Run, in agents/opus-5.5-high:  python scripts/FILE KEY WORKDIR COUNT SECONDS [DEFINITIONS.json]
"""

import json
import os
import pickle
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main(key, work, count, seconds, defs=None):
    lab, log = Path(work) / f"{key}.pkl", open(Path(work) / f"{key}.new.log", "a", encoding="utf8")
    run = lambda *a, t=None: subprocess.run([sys.executable, *map(str, a)], stdout=log, stderr=subprocess.STDOUT, timeout=t).returncode  # noqa: E731
    if not lab.exists():
        if defs:
            code = f"import json,allorders_labels as a\nm=[x for x in json.load(open(r'{defs}',encoding='utf8'))['models'] if x['key']=='{key}'][0]\na.model=lambda k: m|{{'case':str(m['case'])}}\na.main('{key}', r'{lab}')\n"
            run("-c", code)
        else:
            run(HERE / "allorders_labels.py", key, lab)
    if not lab.exists():
        print(key, "no labels", flush=True)
        return
    d = pickle.load(open(lab, "rb"))
    top = int(os.environ.get("W2_MAXFIELDS", "62"))  # above 62 the bit masks of the older programs are not valid; the solvers here do not use them
    cl = sorted((z for z in d["classes"] if z["flat"] and z["invariant"] <= top), key=lambda z: -z["invariant"] if top <= 62 else z["invariant"])
    print(key, "characters", len(d["chars"]), "classes", len(d["classes"]), "usable", len(cl), [(z["symmetry"], z["invariant"], z["first"]) for z in cl][:12], "all:", [(z["symmetry"], z["invariant"], z["flat"]) for z in d["classes"]][:30], flush=True)
    os.environ["ALLORDERS_NOTOP"] = "1"
    for z in cl[: int(count)]:
        ch, terms = z["first"], Path(work) / f"{key}.t{z['first']}.pkl"
        if not terms.exists():
            try:
                run(HERE / "e62f_set_rules.py", lab, ch, terms, 8, 7, 8, t=2400)
            except subprocess.TimeoutExpired:
                print(key, "char", ch, "term lists: time", flush=True)
                continue
        if terms.exists():
            run(HERE / "wide2_chosen.py", "zeros", lab, terms, ch, 8, "1,2", 100000, seconds, HERE.parent / "data" / f"wide2_chosen_{key}.jsonl")
            print(key, "char", ch, "done", flush=True)
    print(json.dumps({"key": key, "done": True}), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
