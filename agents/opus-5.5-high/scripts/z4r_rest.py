# ruff: noqa: E501
r"""z4r_rest_action.py over every model where the lattice test of plane-exchange finds W -> -W but not by construction (task z4r-rest).

The list is read from data/plane_exchange.json (20 of the 78, 9 of the 91, 14 + 17 of wide-2; 48 distinct). One child process at a time, watched as in
z4r_scan.py (private bytes, limit Z4R_CAP + 5 MB, 120 MB while the Unity editor runs). A child that passes SECONDS is stopped and what it wrote is kept.
Run: python FILE WORKDIR OUT.jsonl SECONDS [KEY ...]        (done keys are skipped)
"""

import json
import sys
import time
from pathlib import Path

from z4r_scan import run

HERE = Path(__file__).parent
SKIP = {"E62FC0CF2572": "other local agent (allorders-scan); used here only as control"}


def keys():
    """[(key, list, kinds, kinds that keep the frame)] in the order: frame kept first."""
    d = json.load(open("data/plane_exchange.json", encoding="utf8"))["exact test"]
    out, n78 = {}, 0
    for x in d:
        if x["list"] == "78":
            key, n78 = f"78:{n78}", n78 + 1
        else:
            key = x["key"]
        if x["list"] in ("78", "91", "wide-2 first 25", "wide-2 second 70") and x["W -> -W"] and not x["by construction"]:
            out.setdefault(key, [key, x["list"].split()[0], x["W -> -W"], x["SM frame kept"]])
    return sorted(out.values(), key=lambda t: (not t[3], ["78", "91", "wide-2"].index(t[1])))


def main(work, out, seconds, *only):
    work = Path(work)
    work.mkdir(exist_ok=True)
    have = {json.loads(x)["key"] for x in open(out, encoding="utf8")} if Path(out).exists() else set()
    for key, lst, kinds, frame in keys():
        if key in have or (only and key not in only):
            continue
        t = time.time()
        if key in SKIP:
            rec = {"key": key, "verdict": "skipped: " + SKIP[key]}
        else:
            tag = key.replace(":", "_")
            code, mb = run([HERE / "z4r_rest_action.py", key, work / f"{tag}.json"], work / f"{tag}.log", float(seconds))
            rec = json.load(open(work / f"{tag}.json", encoding="utf8")) if (work / f"{tag}.json").exists() else {"key": key}
            rec["child"] = [code, mb]
            if code != 0:
                rec["log tail"] = (work / f"{tag}.log").read_text(encoding="utf8")[-500:]
        rec |= {"list": lst, "lattice test: kinds": kinds, "lattice test: kinds that keep the frame": frame, "seconds": round(time.time() - t)}
        with open(out, "a", encoding="utf8") as fo:
            fo.write(json.dumps(rec, default=int) + "\n")
        acts = [a for a in rec.get("actions", []) if isinstance(a.get("sweep"), dict)]
        print(key, lst, "child", rec.get("child"), rec.get("verdict", ""), [(a["kind"], a["lift"], a["sweep"].get("gamma that pass"), a["sweep"].get("dim 5 with up rank 3"), a["sweep"].get("clean with up rank 3")) for a in acts], f"{rec['seconds']} s", flush=True)
    print("ALL DONE", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
