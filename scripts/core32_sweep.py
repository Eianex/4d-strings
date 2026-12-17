"""Sweep of the level-1-colour points (core-32, R620-): census, frozen spectra, u^c filter, floors.

Usage (nice it; checkpoints in local/core32, each stage resumable):
  python scripts/core32_sweep.py census            # R541 census + g0 levels per class (~15 min)
  python scripts/core32_sweep.py build [labels]    # frozen spectra of the selected classes
  python scripts/core32_sweep.py filter            # u^c filter + floors on every built point
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = Path("/home/ubuntu/work/4d-strings/local/core32")
if not OUT.parent.exists():
    OUT = ROOT / "local" / "core32"
OUT.mkdir(parents=True, exist_ok=True)
(OUT / "points").mkdir(exist_ok=True)


def census() -> None:
    from strings4d import core_thirtytwo as m
    from strings4d import core_twentynine as c29

    path = OUT / "census.json"
    if path.exists():
        rows = json.loads(path.read_text())
    else:
        t = time.time()
        rows = [{"label": f"c{i}", "roots": [list(x) for x in rt[0]], "det": rt[1],
                 "points": w, "rep": [[list(r) for r in blk] for blk in rep]}
                for i, (rt, w, rep) in enumerate(c29.census_labels())]
        path.write_text(json.dumps(rows))
        print(f"census {len(rows)} classes, {time.time() - t:.0f}s", flush=True)
    for r in rows:
        if "g0" in r:
            continue
        t = time.time()
        r["g0"] = m.class_g0(r["label"], m.rep_of(r))
        r["g0_seconds"] = round(time.time() - t, 1)
        print(r["label"], r["g0"], flush=True)
        path.write_text(json.dumps(rows))


def build(labels: list) -> None:
    from strings4d import core_thirtytwo as m

    rows = json.loads((OUT / "census.json").read_text())
    sel = [r for r in rows if m.has_level1_colour(r["g0"])]
    if labels and labels[0].startswith("part="):     # part=k/n: every n-th class from k
        k, n = map(int, labels[0][5:].split("/"))
        sel = sel[k::n]
    elif labels:
        sel = [r for r in sel if r["label"] in labels]
    for r in sel:
        p = OUT / "points" / f"{r['label']}.json"
        if p.exists():
            continue
        t = time.time()
        try:
            d = m.build_class_point(r["label"], m.rep_of(r))
        except Exception as e:  # record and go on
            d = {"error": repr(e)}
        d["label"], d["seconds"] = r["label"], round(time.time() - t, 1)
        p.write_text(json.dumps(d))
        print(r["label"], d.get("which"), d.get("checks"), d.get("error"), d["seconds"],
              flush=True)


if __name__ == "__main__":
    stage = sys.argv[1]
    if stage == "census":
        census()
    elif stage == "build":
        build(sys.argv[2:])


def balanced() -> None:
    """Chi-free spectra of the R520 points with B3 = A2(-2) (one at a time, ~10-30 min)."""
    from strings4d import core_thirtytwo as m

    for name in ("A2^2+D4+E6+E8", "A1+D4+E6+E8", "A2+D4+E6+E8", "D4+E8^2"):
        p = OUT / "points" / f"bal-{name}.json"
        if p.exists():
            continue
        t = time.time()
        try:
            d = m.build_balanced_point(name)
        except Exception as e:
            d = {"name": name, "error": repr(e)}
        d["seconds"] = round(time.time() - t, 1)
        p.write_text(json.dumps(d))
        print(name, d.get("factors"), d.get("anomaly"), d.get("error"), d["seconds"], flush=True)


def _points():
    """(tag, builder) for every computable level-1-colour reading."""
    from strings4d import core_thirty as c30
    from strings4d import core_thirtytwo as m

    raws = [m.e7_raw()]
    tri = json.loads(c30.TRI_DATA.read_text())
    tri["name"] = "D4+E7+E8"
    raws.append(tri)
    for p in sorted((OUT / "points").glob("bal-*.json")):
        d = json.loads(p.read_text())
        if "error" not in d:
            raws.append(d)
    for raw in raws:
        for col, weak in m.bal_embeddings(raw):
            yield ("bal", raw["name"], f"{col}/{weak}",
                   lambda raw=raw, col=col, weak=weak: m.bal_point(raw, col, weak))
    frozen = {"su4-Z6I": c30.HERE / "core_twentytwo_point_e7.json"}
    for p in sorted((OUT / "points").glob("c*.json")):
        d = json.loads(p.read_text())
        if "error" not in d:
            frozen[p.stem] = p
    for lab, path in frozen.items():
        for (a, b), i3, al, il in m.embeddings(path):
            yield ("II" if lab != "su4-Z6I" else "I", lab, f"{i3}/{il}/{al}",
                   lambda path=path, a=a, b=b, al=al, i3=i3, il=il:
                   m.gen_point(path, a, b, al, i3, il))


def filt(only: list) -> None:
    from strings4d import core_thirtytwo as m

    path = OUT / "filter.json"
    res = json.loads(path.read_text()) if path.exists() else {}
    for fam, lab, emb, mk in _points():
        key = f"{lab}|{emb}"
        if key in res or (only and lab not in only):
            continue
        t = time.time()
        pt = mk()
        r = m.sweep_point(pt, full=False)
        res[key] = {"family": fam, "point": lab, "emb": emb, **r,
                    "seconds": round(time.time() - t, 1)}
        print(key, res[key].get("direct", {}).get("uc"), res[key].get("conj", {}).get("uc"),
              round(time.time() - t, 1), flush=True)
        path.write_text(json.dumps(res, indent=0))


def floors(only: list, fams: tuple = (3, 2, 1)) -> None:
    """Full exact floors on every reading whose three-u^c price is <= 1.7."""
    from fractions import Fraction

    from strings4d import core_thirty as c30

    path = OUT / "filter.json"
    fpath = OUT / "floors.json"
    out = json.loads(fpath.read_text()) if fpath.exists() else {}
    builders = {f"{lab}|{emb}": mk for _, lab, emb, mk in _points()
                if not only or lab in only}
    res = json.loads(path.read_text())
    for key, v in res.items():
        if key not in builders:
            continue
        for rd in ("direct", "conj"):
            u = v.get(rd, {}).get("uc")
            if u is None or Fraction(u) > Fraction(17, 10):
                continue
            k2 = f"{key}|{rd}"
            if k2 in out and all(str(f) in out[k2] for f in fams):
                continue
            pt = builders[key]()
            if rd == "conj":
                pt = c30.conjugate(pt)
            rec = out.get(k2, {})
            for f in fams:
                if str(f) in rec:
                    continue
                t = time.time()
                r = c30.floor(pt, f)
                rec[str(f)] = {"floor": None if r.get("exact") is None else str(r["exact"]),
                               "index": r.get("index"), "attained": r.get("attained"),
                               "S": None if r["S"] is None else [[i, str(y)] for i, y in r["S"]],
                               "nodes": r["nodes"], "seconds": round(time.time() - t, 1)}
                out[k2] = rec
                fpath.write_text(json.dumps(out, indent=0))
                print(k2, f, rec[str(f)]["floor"], rec[str(f)]["index"], rec[str(f)]["seconds"],
                      flush=True)


def anatomy(only: list) -> None:
    """Add the u^c anatomy to filter entries computed before it existed."""
    from strings4d import core_thirty as c30
    from strings4d import core_thirtytwo as m

    path = OUT / "filter.json"
    res = json.loads(path.read_text())
    for _, lab, emb, mk in _points():
        key = f"{lab}|{emb}"
        if key not in res or (only and lab not in only):
            continue
        pt = None
        for rd in ("direct", "conj"):
            r = res[key].get(rd, {})
            if r.get("uc") is None or "anatomy" in r:
                continue
            pt = pt or mk()
            p = c30.conjugate(pt) if rd == "conj" else pt
            u = m.uc_price(p)
            an = m.uc_anatomy(p, u["S"])
            r["anatomy"] = {k: v for k, v in an.items() if k != "gram"}
            print(key, rd, r["uc"], an.get("bound"), an.get("A2"), flush=True)
        path.write_text(json.dumps(res, indent=0))


if __name__ == "__main__" and sys.argv[1] == "anatomy":
    anatomy(sys.argv[2:])
if __name__ == "__main__" and sys.argv[1] == "floors":
    floors(sys.argv[2:])
if __name__ == "__main__" and sys.argv[1] == "balanced":
    balanced()
if __name__ == "__main__" and sys.argv[1] == "filter":
    filt(sys.argv[2:])
