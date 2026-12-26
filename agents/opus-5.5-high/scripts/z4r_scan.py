# ruff: noqa: E501
r"""Scan of the contents with the half turn by construction: clean Z4^R symmetries and the F count over all subsets of vevs (task z4r-scan).

For each content, one child process at a time (this driver only waits and watches the memory of the child):
  z4r_e16b_phases.py   half turn on the covariant lattice, compared with plane_exchange_action.py
  z4r_e16b_gamma.py    every gamma of order 4; the clean ones grouped by (vevs, equations)
  z4r_scan_tree.py     per distinct clean set: optimistic level; if a subset survives, the finite level (masses and real F terms up to 8 vevs)
Budget: BUDGET seconds of tree per content, shared between its sets (at least 300 s each, fewest equations - vevs first). A child above Z4R_CAP + 5 MB of private
bytes is stopped (default 190; the children check themselves against Z4R_CAP). OPENBLAS_NUM_THREADS=1 is needed: each BLAS thread commits about 30 MB.
Results: one JSON line per content in OUT.jsonl; done contents are skipped, so the scan can be restarted.
Run: python FILE WORKDIR OUT.jsonl ENUM.exe BUDGET KEY[=BUDGET] ...
"""

import json
import os
import pickle
import re
import subprocess
import sys
import time
from pathlib import Path

import psutil

HERE = Path(__file__).parent
CAP = float(os.environ.get("Z4R_CAP", "190")) + 5


def models():
    """{key: phases argument}"""
    out = {}
    good = {}
    for x in map(json.loads, open("data/a2cubed_check.jsonl", encoding="utf8")):
        good[x["row"]] = [(m["order"], m["torsion"]) for m in x["models"]]
    for i, m in enumerate(json.load(open("data/a2cubed_definitions.json", encoding="utf8"))["models"]):
        if str(m["case"]) in {"5", "6", "12", "20", "21"} and good.get(i):
            o, t = good[i][0]
            out[f"78:{i}"] = f"78:{i}:{o}:{t}"
    for i, m in enumerate(json.load(open("data/a2cubed_wide.json", encoding="utf8"))["models"]):
        if str(m["case"]) in {"5", "6", "12", "20", "21"} and all(m["passes [P<=18, F3, F4, F5]"]):
            o, t = m["engine (order of planes, torsion)"]
            out[m["key"]] = f"wide:{i}:{o}:{t}"
    return out


def run(args, log, seconds):
    """Runs a child with its output in `log`; returns (code or reason, peak MB)."""
    peak, t0, seen = 0, time.time(), [0, False]
    with open(log, "w", encoding="utf8") as fo:
        p = subprocess.Popen([sys.executable, *map(str, args)], stdout=fo, stderr=subprocess.STDOUT)
        ps = psutil.Process(p.pid)
        while p.poll() is None:
            time.sleep(0.3)
            try:
                mb = max(c.memory_info().private for c in [ps, *ps.children(recursive=True)]) / 2**20
            except psutil.Error:
                break
            peak = max(peak, mb)
            if time.time() - seen[0] > 10:                    # the cap is 120 MB while the Unity editor runs
                seen[:] = time.time(), any(q.info["name"] == "Unity.exe" for q in psutil.process_iter(["name"]))
            cap = min(CAP, float(os.environ.get("Z4R_UNITY_CAP", "120"))) if seen[1] else CAP
            if mb > cap or time.time() - t0 > seconds:
                for c in ps.children(recursive=True):
                    c.kill()
                p.kill()
                return ("memory" if mb > cap else "time"), round(peak)
    return p.wait(), round(peak)


def content(key, arg, work, exe, budget):
    tag = key.replace(":", "_")
    ph, gm = work / f"{tag}.pkl", work / f"{tag}_g.pkl"
    rec, t0 = {"key": key, "phases argument": arg, "budget": budget}, time.time()
    if not ph.exists():
        code, mb = run([HERE / "z4r_scan_phases.py", arg, ph], work / f"{tag}_phases.log", 1800)
        rec["phases run"] = [code, mb]
    log = (work / f"{tag}_phases.log").read_text(encoding="utf8")
    m = re.search(r"comparison: relations (\d+) \| violated, not by a half (\d+) \| violated by a half after the choice of signs (\d+)", log)
    rec["phases: relations, violated, violated by a half"] = list(map(int, m.groups())) if m else None
    if not ph.exists() or not m or int(m[2]) or int(m[3]):
        return rec | {"verdict": "undecided: phases", "log tail": log[-400:]}
    if not gm.exists():
        code, mb = run([HERE / "z4r_scan_gamma.py", ph, gm], work / f"{tag}_gamma.log", 1800)
        rec["gamma run"] = [code, mb]
    if not gm.exists():
        return rec | {"verdict": "undecided: gamma sweep not finished"}
    log = (work / f"{tag}_gamma.log").read_text(encoding="utf8") if (work / f"{tag}_gamma.log").exists() else ""
    for pat, name in ((r"^(\{.*\}) kept (\d+)$", "sweep"), (r"^class, up rank by phase (.*)$", "classes")):
        m = re.search(pat, log, re.M)
        rec[name] = m.group(0) if m else None
    G = pickle.load(open(gm, "rb"))
    clean = [g for g in G["gammas"] if g["class"] == "clean"]
    rec["clean gammas"] = sum(g["number"] for g in clean)
    rec["clean sets (vevs, equations)"] = [[len(g["S"]), len(g["X"])] for g in clean]
    rec["dim 5 sets"] = sum(g["class"] == "dim 5" for g in G["gammas"])
    rec["seconds before the trees"] = round(time.time() - t0)
    if not clean:
        return rec | {"verdict": "no clean symmetry"}
    order = sorted(range(len(clean)), key=lambda i: (len(clean[i]["X"]) - len(clean[i]["S"]), i))
    sets, live = [], []
    for i in order:                                            # probe: hidden data and masses with every vev on
        out = work / f"{tag}_p{i}"
        code, mb = run([HERE / "z4r_scan_tree.py", ph, gm, i, 8, 0, 99, exe, out, 0, "auto", 0], f"{out}.log", 1800)
        r = json.load(open(f"{out}.json")) if Path(f"{out}.json").exists() else {"index": i, "result": f"stopped: {code}"}
        (live if r["result"] == "probe" else sets).append(r)
    left = float(budget)
    for pos, r0 in enumerate(live):
        i = r0["index"]
        if left <= 0:
            sets.append(r0 | {"result": "not looked at"})
            continue
        K = 10 if r0["vevs"] <= 30 else 8
        alloc = max(300.0, left / (len(live) - pos))
        t1 = time.time()
        out = work / f"{tag}_t{i}"
        code, mb = run([HERE / "z4r_scan_tree.py", ph, gm, i, K, 0, 99, exe, out, alloc, "auto", 0], f"{out}.log", alloc + 900)
        r = json.load(open(f"{out}.json")) if Path(f"{out}.json").exists() else r0 | {"result": f"stopped: {code}", "last": Path(f"{out}.log").read_text(encoding="utf8")[-300:]}
        r["peak MB"] = mb
        if r["result"] == "found":
            out2 = work / f"{tag}_f{i}"
            code, mb = run([HERE / "z4r_scan_tree.py", ph, gm, i, 8, 8, 99, exe, out2, alloc, "auto", 1], f"{out2}.log", alloc + 1800)
            r["finite level"] = json.load(open(f"{out2}.json")) if Path(f"{out2}.json").exists() else {"result": f"stopped: {code}", "last": Path(f"{out2}.log").read_text(encoding="utf8")[-300:]}
            r["finite level"]["peak MB"] = mb
        left -= time.time() - t1
        sets.append(r)
    rec["sets"] = sets

    def kind(r):
        f, h = r.get("finite level", {}).get("result"), r.get("hidden", {})
        if r["result"] in ("no masses", "complete"):
            return "undecided: hidden" if r["result"] == "complete" and h.get("tied multiplets") and not h.get("t2") else "excluded"
        if f == "found":
            return "candidate"
        if r["result"] == "found" and f in ("complete", "no masses up to KM"):
            return "undecided: only at high order"
        return "undecided: not finished, memory" if "memory" in (str(r["result"]) + str(f)) else "undecided: not finished"

    ks = [kind(r) for r in sets]
    rec["verdict"] = "candidate" if "candidate" in ks else "excluded" if set(ks) == {"excluded"} else sorted(k for k in ks if k != "excluded")[0] if any(k != "excluded" for k in ks) else "excluded"
    rec["set verdicts"] = ks
    return rec


def main(work, out, exe, budget, *keys):
    work = Path(work)
    work.mkdir(exist_ok=True)
    ms = models()
    have = {json.loads(x)["key"] for x in open(out, encoding="utf8")} if Path(out).exists() else set()
    for kb in keys:
        key, _, b = kb.partition("=")
        if key in have:
            continue
        t = time.time()
        try:
            rec = content(key, ms[key], work, exe, float(b or budget))
        except Exception as err:  # noqa: BLE001
            rec = {"key": key, "verdict": "undecided: failed", "error": repr(err)[:300]}
        rec["seconds"] = round(time.time() - t)
        with open(out, "a", encoding="utf8") as fo:
            fo.write(json.dumps(rec, default=int) + "\n")
        print(key, rec["verdict"], rec.get("clean gammas"), rec.get("clean sets (vevs, equations)"), rec.get("set verdicts"), f"{rec['seconds']} s", flush=True)
    print("ALL DONE", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
