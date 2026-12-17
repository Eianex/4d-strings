"""core-45 (R800-R802): complete frame enumeration for the Z6-II classes without a spectrum.

For each class: every outer automorphism class of g_L with an integral Phi
(core_fortyfive.shift_frame_all) x every shift beta in (1/12 Z / Z)^r solving the root and
order-6 equations (core_fortyfive.shift_candidates). Each candidate gets core-32's checks and
every consistent one is kept. Checkpoint after every candidate.

Usage: python scripts/core45_frames.py count <labels>   # candidate lists (cand-<lab>.json)
       python scripts/core45_frames.py build <labels>   # checks on every candidate
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = Path("/home/ubuntu/work/4d-strings/local/core45")
if not OUT.parent.exists():
    OUT = ROOT / "local" / "core45"
(OUT / "points").mkdir(parents=True, exist_ok=True)
CENSUS = OUT.parent / "core39" / "census.json"
CONST0 = os.environ.get("CORE45_CONST0") == "1"   # skip traces when the level constant is not 0
REV = os.environ.get("CORE45_REV") == "1"         # a second worker from the end of the list


def _name(lab: str) -> str:
    from strings4d import core_fortyfive as m45
    from strings4d import core_thirtytwo as m
    from strings4d import core_twentyseven as c27

    m45.use_all_automorphisms()
    m45.use_mod12()
    rows = {r["label"]: r for r in json.loads(CENSUS.read_text())}
    return c27.register(f"II-{lab}", *m.rep_of(rows[lab])), m.rep_of(rows[lab])


def count(lab: str) -> list:
    from strings4d import core_fortyfive as m45
    from strings4d import core_seventeen as c17
    from strings4d import core_twentyseven as c27

    path = OUT / f"cand-{lab}.json"
    if path.exists():
        return json.loads(path.read_text())
    name, _ = _name(lab)
    sf = c17.shift_frame(name, c27.KEY)
    res = []
    for fl in range(len(sf["choices"])):
        c = m45.shift_candidates(name, fl)
        res.append({"flip": fl, "aut": [int(x) for x in sf["choices"][fl]],
                    "n12": len(c["solutions"]), "n6roots": c["n_den6_roots_only"],
                    "n6o6": c["n_den6_order6"], "lift12": c["lift12"],
                    "sols": [list(x) for x in c["solutions"]]})
    path.write_text(json.dumps(res))
    return res


def build(lab: str) -> None:
    from strings4d import core_fortyfive as m45

    name, rep = _name(lab)
    cands = count(lab)
    path = OUT / f"frames-{lab}{'-rev' if REV else ''}.json"
    log = json.loads(path.read_text()) if path.exists() else {"tried": []}
    done = {(t[0], t[1]) for t in log["tried"]}
    other = OUT / f"frames-{lab}{'' if REV else '-rev'}.json"
    if REV:
        cands = cands[::-1]
    if log.get("exhausted"):
        return
    if log.get("consistent") and not isinstance(log["consistent"][0], list):
        log["consistent"] = [log["consistent"]]
    for c in cands:
        for i in range(c["n12"]):
            if (c["flip"], i) in done:
                continue
            if other.exists() and [c["flip"], i] in [t[:2] for t in
                                                     json.loads(other.read_text())["tried"]]:
                log["met"] = [c["flip"], i]          # the two workers have met
                path.write_text(json.dumps(log))
                print(lab, "met the other worker", flush=True)
                return
            t = time.time()
            r = m45.candidate_checks(name, (c["flip"], i), CONST0)
            lv = r.get("level") or (r.get("checks") or {}).get("level") or {}
            log["tried"].append([c["flip"], i, r["status"], round(time.time() - t, 1),
                                 r.get("why", "")[:80],
                                 {str(k): v["const"] for k, v in lv.items()}])
            if r["status"] == "consistent":
                d = r["point"]
                d.update(checks=r["checks"], rep=[list(map(list, b)) for b in rep],
                         label=lab, which12=[c["flip"], i], aut=c["aut"],
                         beta12=c["sols"][i])
                (OUT / "points" / f"{lab}-{c['flip']}-{i}.json").write_text(json.dumps(d))
                log.setdefault("consistent", []).append([c["flip"], i, r["checks"]["empty_sectors"],
                                                         r["checks"]["sectors"]])
            path.write_text(json.dumps(log))
            print(lab, c["flip"], i, r["status"], round(time.time() - t, 1), r.get("why", ""),
                  flush=True)
    log["exhausted"] = True
    path.write_text(json.dumps(log))
    print(lab, "exhausted", len(log["tried"]), flush=True)


def levels(lab: str) -> None:
    """core_fortyfive.level_match (theta and theta^5) on every candidate of a class."""
    from strings4d import core_fortyfive as m45

    name, _ = _name(lab)
    path = OUT / f"levels-{lab}.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    for c in count(lab):
        for i in range(c["n12"]):
            key = f"{c['flip']},{i}"
            if key in out:
                continue
            try:
                out[key] = {str(k): m45.level_match(name, k, (c["flip"], i)) for k in (1, 5)}
            except AssertionError as e:
                out[key] = {"error": repr(e)[:80]}
            path.write_text(json.dumps(out))
    print(lab, "levels", len(out), flush=True)


def report() -> None:
    """tests/data/core45.json: candidate counts, check outcomes, consistent frames, the balanced
    point and the spectra sweeps (rows without flats)."""
    from collections import Counter

    data: dict = {"classes": {}}
    for lab in ("c70", "c87", "c88", "c89", "c101", "c107", "c96"):
        cp, fp = OUT / f"cand-{lab}.json", OUT / f"frames-{lab}.json"
        if not cp.exists():
            data["classes"][lab] = {"error": "not counted"}
            continue
        cands = json.loads(cp.read_text())
        log = json.loads(fp.read_text()) if fp.exists() else {"tried": []}
        rp = OUT / f"frames-{lab}-rev.json"
        if rp.exists():                 # merge the second worker's log
            rev = json.loads(rp.read_text())
            seen = {tuple(t[:2]) for t in log["tried"]}
            log["tried"] += [t for t in rev["tried"] if tuple(t[:2]) not in seen]
            log["consistent"] = log.get("consistent", []) + rev.get("consistent", [])
        allc = {(c["flip"], i) for c in cands for i in range(c["n12"])}
        log["exhausted"] = {tuple(t[:2]) for t in log["tried"]} >= allc
        data["classes"][lab] = {
            "automorphisms": len(cands),
            "per_flip": [{k: c[k] for k in ("flip", "aut", "n6roots", "n6o6", "n12", "lift12")}
                         for c in cands],
            "candidates": sum(c["n12"] for c in cands), "tried": len(log["tried"]),
            "status": dict(Counter(t[2] for t in log["tried"])),
            "consistent": log.get("consistent", []), "exhausted": bool(log.get("exhausted")),
            "level_consts": sorted({json.dumps(t[5]) for t in log["tried"] if len(t) > 5})}
    for lab, v in data["classes"].items():      # level constant of every consistent frame
        fps = [OUT / f"frames-{lab}.json", OUT / f"frames-{lab}-rev.json"]
        if "error" in v or not fps[0].exists():
            continue
        const = {(t[0], t[1]): (t[5] if len(t) > 5 else {}) for fp in fps if fp.exists()
                 for t in json.loads(fp.read_text())["tried"]}
        for c in v["consistent"]:
            c.append(const.get((c[0], c[1]), {}))
        v["level_matched_consistent"] = [c[:2] for c in v["consistent"]
                                         if c[4] and all(x == "0" for x in c[4].values())]
    for name, key in (("bal-A1+D4+E6+E8.json", "balanced_certificate"),
                      ("bal-gut.json", "balanced_gut")):
        p = OUT / name
        if p.exists():
            d = json.loads(p.read_text())
            data[key] = d.get("certificate") if key == "balanced_certificate" else d
    for name, key in (("bal-sweep.json", "balanced_sweep"), ("spectra.json", "spectra")):
        p = OUT / name
        if p.exists():
            d = json.loads(p.read_text())
            for v in d.values():
                if isinstance(v, dict) and isinstance(v.get("budget"), dict):
                    v["budget"].pop("S", None)
            data[key] = d
    dst = ROOT / "tests" / "data" / "core45.json"
    dst.write_text(json.dumps(data, indent=0) + "\n")
    print({k: (v.get("status"), v.get("exhausted")) for k, v in data["classes"].items()})


if __name__ == "__main__":
    stage = sys.argv[1]
    if stage == "report":
        report()
    for lab in sys.argv[2:]:
        {"count": count, "build": build, "levels": levels}[stage](lab)
