"""core-39 (R740-): finish core-32's Z6-II level-1-colour census and re-run its capped searches.

Reuses scripts/core32_sweep.py stage by stage with its own checkpoint folder (local/core39).

Usage (nice it; every stage resumable, results written after each item):
  python scripts/core39_census.py missing            # list the classes core-32 did not compute
  python scripts/core39_census.py build k/n          # frozen spectra, worker k of n
  python scripts/core39_census.py filter [labels]    # u^c filter on built points
  python scripts/core39_census.py floors k/n         # three-family floors (raised caps)
  python scripts/core39_census.py recap k/n          # core-32's capped searches with raised caps
"""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("core32_sweep", ROOT / "scripts" / "core32_sweep.py")
s32 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s32)
OUT32 = s32.OUT
OUT = OUT32.parent / "core39"
(OUT / "points").mkdir(parents=True, exist_ok=True)
if not (OUT / "census.json").exists():
    shutil.copy(OUT32 / "census.json", OUT / "census.json")
CAP, SECONDS = 2_000_000, 600       # raised caps (core-32: 200000 nodes, 300 s)


def done32() -> set:
    return {v["point"] for v in json.loads((OUT32 / "filter.json").read_text()).values()}


def missing() -> list:
    from strings4d import core_thirtytwo as m

    rows = json.loads((OUT / "census.json").read_text())
    d = done32()
    out = [r for r in rows if m.has_level1_colour(r["g0"]) and r["label"] not in d]
    # su(6)_1 / so(10)_1 classes first (the only ones with a level-1 A4 of roots in g0)
    return sorted(out, key=lambda r: not any(t in ("su(6)", "so(10)")
                                             for t, _ in r["g0"]["factors"]))


def build(part: str) -> None:
    from strings4d import core_thirtytwo as m

    k, n = map(int, part.split("/"))
    for r in missing()[k::n]:
        build_one(r, m)


def build_one(r: dict, m) -> None:
    """Frozen spectrum of one class (copied if core-32 built it without sweeping it)."""
    p = OUT / "points" / f"{r['label']}.json"
    if p.exists():
        return
    old = OUT32 / "points" / p.name           # core-32 built it but never swept it
    if old.exists() and "error" not in json.loads(old.read_text()):
        shutil.copy(old, p)
        print(r["label"], "copied from core-32", flush=True)
        return
    t = time.time()
    try:
        d = m.build_class_point(r["label"], m.rep_of(r))
    except Exception as e:  # record and go on
        d = {"error": repr(e)[:400]}
    d["label"], d["seconds"] = r["label"], round(time.time() - t, 1)
    p.write_text(json.dumps(d))
    print(r["label"], d.get("which"), d.get("checks"), d.get("error"), d["seconds"],
          flush=True)


FILTER_SECONDS = 180


def _uc_price_capped(pt, families: int = 3) -> dict:
    """core_thirtytwo.uc_price with a wall-clock cap; a capped filter returns price -1 (the
    reading is then sent to the bounded floor search; the report shows uc = '-1')."""
    import signal
    from fractions import Fraction

    from strings4d import core_thirty as c30

    signal.signal(signal.SIGALRM, s32._timeout)
    signal.alarm(FILTER_SECONDS)
    try:
        r = c30.floor(pt, families, need=("u",), max_nodes=CAP)
        signal.alarm(0)
    except (RuntimeError, TimeoutError):
        signal.alarm(0)
        return {"price": Fraction(-1), "S": None, "nodes": -1}
    return {"price": r.get("exact"), "S": r["S"], "nodes": r["nodes"]}


def _use(out: Path) -> None:
    from strings4d import core_thirtytwo as m

    s32.OUT = out
    s32.CAP, s32.SECONDS = CAP, SECONDS
    m.uc_price = _uc_price_capped


def _only_class_points(out: Path, labels: tuple = ()):
    """core32_sweep._points restricted to the Z6-II frozen points of this folder."""
    from strings4d import core_thirtytwo as m

    for p in sorted((out / "points").glob("c*.json")):
        if labels and p.stem not in labels:
            continue
        d = json.loads(p.read_text())
        if "error" in d:
            continue
        for k, ((a, b), i3, al, il) in enumerate(m.embeddings(p)):
            yield ("II", p.stem, f"{i3}/{il}/{k}",
                   lambda path=p, a=a, b=b, al=al, i3=i3, il=il:
                   m.gen_point(path, a, b, al, i3, il))


def capped32() -> list:
    """Keys 'point|emb|reading' whose three-family search hit the core-32 caps (and was not
    finished by a later run)."""
    fl: dict = {}
    for f in sorted(OUT32.glob("floors*.json")):
        for key, v in json.loads(f.read_text()).items():
            if "3" in v and fl.get(key) not in (None, "cap"):
                continue
            if "3" in v:
                fl[key] = v["3"]["floor"]
    return sorted(k for k, v in fl.items() if v == "cap")


def _floor_rec(pt, ub: float | None = None, seconds: int = 300, cap: int = 200_000) -> dict:
    """One three-family search. ub: only flats with price <= ub are searched (a budget
    certificate: 'none' means no three-family hypercharge with k_Y <= ub)."""
    import math
    import signal

    from strings4d import core_thirty as c30

    t = time.time()
    signal.signal(signal.SIGALRM, s32._timeout)
    signal.alarm(seconds)
    try:
        r = c30.floor(pt, 3, max_nodes=cap, ub=math.inf if ub is None else ub)
        signal.alarm(0)
    except (RuntimeError, TimeoutError):
        signal.alarm(0)
        return {"floor": "cap", "nodes": cap, "seconds": round(time.time() - t, 1), "ub": ub}
    return {"floor": None if r.get("exact") is None else str(r["exact"]),
            "index": r.get("index"), "attained": r.get("attained"),
            "S": None if r["S"] is None else [[i, str(y)] for i, y in r["S"]],
            "nodes": r["nodes"], "seconds": round(time.time() - t, 1), "ub": ub}


EXACT_SECONDS = int(os.environ.get("CORE39_EXACT", "90"))  # the unbounded search above the budget
UB = 1.7 + 1e-9      # the budget bound (exact rational re-verification of any flat found)


def two_step(pt) -> dict:
    """Budget-bounded search first (complete below 1.7: the exact floor if it is <= 1.7), then,
    if no flat is <= 1.7, a short unbounded search for the value above the budget."""
    rec = {"budget": _floor_rec(pt, UB, SECONDS, CAP)}
    if rec["budget"]["floor"] is None and EXACT_SECONDS:
        rec["exact"] = _floor_rec(pt, None, EXACT_SECONDS, 200_000)
    return rec


def floors(k: int, n: int, only: str = "", tag: str = "") -> None:
    """two_step on every reading of the new classes whose three-u^c price is <= 1.7."""
    from fractions import Fraction

    from strings4d import core_thirty as c30

    path = OUT / f"floors-{k}{tag}.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    res = json.loads((OUT / "filter.json").read_text())
    todo = []
    for key, v in sorted(res.items()):
        if only and v["point"] != only:
            continue
        for rd in ("direct", "conj"):
            u = v.get(rd, {}).get("uc")
            if u is not None and Fraction(u) <= Fraction(17, 10):
                todo.append(f"{key}|{rd}")
    todo = [x for x in (todo if only else todo[k::n]) if x not in out]
    builders = {}
    for key in todo:
        lab = key.split("|")[0]
        if lab not in builders:
            builders = {f"{la}|{emb}": mk for _, la, emb, mk
                        in _only_class_points(OUT, (lab,))}
        pt = builders[key.rsplit("|", 1)[0]]()
        if key.endswith("|conj"):
            pt = c30.conjugate(pt)
        out[key] = two_step(pt)
        path.write_text(json.dumps(out, indent=0))
        print(key, {s: r["floor"] for s, r in out[key].items()}, flush=True)


def exact_pass(part: str) -> None:
    """Unbounded searches (EXACT_SECONDS) on readings whose bounded search found no flat <= 1.7
    and that have no unbounded record yet; worker k writes exact-k.json."""
    from strings4d import core_thirty as c30

    k, n = map(int, part.split("/"))
    path = OUT / f"exact-{k}.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    fl = _all_floors()
    todo = sorted(x for x, v in fl.items() if x.startswith("c") and x.split("|")[0] in
                  {p.stem for p in (OUT / "points").glob("c*.json")}
                  and v.get("budget", {}).get("floor", "cap") is None and "exact" not in v)
    bl: dict = {}
    for key in todo[k::n]:
        lab = key.split("|")[0]
        if not any(x.startswith(lab + "|") for x in bl):
            bl = {f"{la}|{emb}": mk for _, la, emb, mk in _only_class_points(OUT, (lab,))}
        pt = bl[key.rsplit("|", 1)[0]]()
        if key.endswith("|conj"):
            pt = c30.conjugate(pt)
        out[key] = {"exact": _floor_rec(pt, None, EXACT_SECONDS, 200_000)}
        path.write_text(json.dumps(out, indent=0))
        print(key, out[key]["exact"]["floor"], flush=True)


def recap(part: str) -> None:
    """core-32's capped three-family searches again, with CAP nodes and SECONDS seconds."""
    from strings4d import core_thirty as c30

    k, n = map(int, part.split("/"))
    path = OUT / f"recap-{k}.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    keys = [x for x in capped32()[k::n] if x not in out]
    labs = {x.split("|")[0] for x in keys}
    builders = {f"{lab}|{emb}": mk for _, lab, emb, mk in s32._points() if lab in labs}
    for key in keys:
        pt = builders[key.rsplit("|", 1)[0]]()
        if key.endswith("|conj"):
            pt = c30.conjugate(pt)
        out[key] = {"budget": _floor_rec(pt, UB, SECONDS, CAP)}
        path.write_text(json.dumps(out, indent=0))
        print(key, out[key]["budget"]["floor"], out[key]["budget"]["seconds"], flush=True)


def _all_floors() -> dict:
    """key -> {'exact': rec, 'budget': rec} from every floors/recap file of this folder."""
    fl: dict = {}
    for f in (sorted(OUT.glob("floors-*.json")) + sorted(OUT.glob("recap-*.json"))
              + sorted(OUT.glob("exact-*.json"))):
        for key, v in json.loads(f.read_text()).items():
            fl.setdefault(key, {}).update(v)
    return fl


def final_floor(rec: dict) -> tuple:
    """(floor, status). budget: the bounded search found the floor (<= 1.7, exact); exact: an
    unbounded search finished (None = no three families at all); above: no flat <= 1.7 and the
    unbounded search was capped (floor > 1.7, value unknown); cap: nothing finished."""
    b = rec.get("budget", {}).get("floor", "cap")
    if b not in (None, "cap"):
        return b, "budget"
    e = rec.get("exact", {}).get("floor", "cap")
    if e != "cap":
        return e, "exact"
    return ("cap", "cap") if b == "cap" else ("cap", "above")


def audit() -> None:
    """reading_audit at every finite three-family floor of the class points (new and recap)."""
    from strings4d import core_thirtynine as m39
    from strings4d import core_thirtytwo as m

    path = OUT / "audit.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    for key, rec in sorted(_all_floors().items()):
        f, st = final_floor(rec)
        if key in out or f in (None, "cap") or not key.startswith("c"):
            continue
        S = (rec["exact"] if st == "exact" else rec["budget"])["S"]
        lab, emb, rd = key.split("|")
        base = OUT / "points" / f"{lab}.json"
        pth = base if base.exists() else OUT32 / "points" / f"{lab}.json"
        (a, b), i3, al, il = m.embeddings(pth)[int(emb.split("/")[2])]
        out[key] = m39.reading_audit(pth, a, b, al, i3, il, rd, S)
        path.write_text(json.dumps(out, indent=0))
        print(key, f, out[key], flush=True)


def report() -> None:
    """Merge into tests/data/core39_census.json (rows without the flats: < 5 MB)."""
    from collections import Counter

    rows32 = json.loads((ROOT / "tests" / "data" / "core32_sweep.json").read_text())["rows"]
    fl = _all_floors()
    aud = json.loads((OUT / "audit.json").read_text()) if (OUT / "audit.json").exists() else {}
    res = json.loads((OUT / "filter.json").read_text()) if (OUT / "filter.json").exists() else {}
    census = {r["label"]: r for r in json.loads((OUT / "census.json").read_text())}
    builds = {}
    for r in missing():
        p = OUT / "points" / f"{r['label']}.json"
        d = json.loads(p.read_text()) if p.exists() else {"error": "not built"}
        builds[r["label"]] = {"error": d.get("error"), "frame": d.get("which"),
                              "seconds": d.get("seconds"),
                              "sectors": (d.get("checks") or {}).get("sectors")}
    rows = []
    for key, v in sorted(res.items()):
        for rd in ("direct", "conj"):
            r = v.get(rd, {})
            k2 = f"{key}|{rd}"
            u = r.get("uc")
            if k2 in fl:
                f, st = final_floor(fl[k2])
            else:
                f, st = None, "no-uc" if u is None else "filtered"   # uc > 1.7: floor > 1.7
            rows.append({"point": v["point"], "emb": v["emb"], "reading": rd, "uc": r.get("uc"),
                         "floor3": f, "status": st,
                         "index3": (fl.get(k2, {}).get(
                             "exact" if st == "exact" else "budget", {}).get("index")),
                         "attained": (fl.get(k2, {}).get(
                             "exact" if st == "exact" else "budget", {}).get("attained")),
                         "audit": aud.get(k2)})
    recap = []
    for key in capped32():
        f, st = final_floor(fl.get(key, {}))
        recap.append({"key": key, "floor3": f, "status": st, "audit": aud.get(key),
                      "attained": fl.get(key, {}).get("budget", {}).get("attained"),
                      "seconds": fl.get(key, {}).get("budget", {}).get("seconds")})
    data = {"classes": {lab: {k: census[lab][k] for k in ("roots", "det", "points", "g0")}
                        for lab in builds},
            "builds": builds, "rows": rows, "recap": recap,
            "caps": {"exact": [200000, 300], "budget": [CAP, SECONDS, UB]},
            "core32_rows": len(rows32)}
    dst = ROOT / "tests" / "data" / "core39_census.json"
    dst.write_text(json.dumps(data, indent=0) + "\n")
    print(Counter(r["status"] for r in rows), Counter(x["status"] for x in recap))
    print({k: v for k, v in builds.items() if v["error"]})
    for r in rows + recap:
        if r["floor3"] not in (None, "cap"):
            print(r.get("point", r.get("key")), r.get("emb"), r.get("reading"), r["floor3"],
                  r["status"], r["audit"])


if __name__ == "__main__":
    stage = sys.argv[1]
    if stage == "missing":
        ms = missing()
        print(len(ms), " ".join(r["label"] for r in ms))
    elif stage == "build":
        build(sys.argv[2])
    elif stage == "filter":
        _use(OUT)
        s32._points = lambda: _only_class_points(OUT, tuple(sys.argv[2:]))
        s32.filt(sys.argv[2:])
    elif stage == "exact":           # second pass: unbounded searches above the budget
        exact_pass(sys.argv[2])
    elif stage == "pipe":            # build -> filter -> floors, class by class
        from strings4d import core_thirtytwo as m

        k, n = map(int, sys.argv[2].split("/"))
        _use(OUT)
        todo = missing()[k::n]
        if sys.argv[3:] == ["rev"]:      # a free worker helps from the other end of a list
            todo = todo[::-1]
        for r in todo:
            if (OUT / "points" / f"{r['label']}.json").exists() and sys.argv[3:] == ["rev"]:
                continue
            build_one(r, m)
            lab = r["label"]
            if "error" in json.loads((OUT / "points" / f"{lab}.json").read_text()):
                continue
            s32._points = lambda lab=lab: _only_class_points(OUT, (lab,))
            s32.filt([lab])
            floors(k, n, lab, "r" if sys.argv[3:] == ["rev"] else "")
    elif stage == "floors":
        k, n = map(int, sys.argv[2].split("/"))
        _use(OUT)
        s32._points = lambda: _only_class_points(OUT)
        floors(k, n)
    elif stage == "recap":
        recap(sys.argv[2])
    elif stage == "audit":
        audit()
    elif stage == "report":
        report()
