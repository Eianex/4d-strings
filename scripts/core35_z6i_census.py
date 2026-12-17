"""Z6-I census beyond the core-22 bounds, with the Q + u^c floor (core-35, R670-).

Author: opus-5.5-high (2026-12-17). Note: notes/core-35.md. Only the primes 2 and 3.

core-27 (section 7) enlarged the R440 census of 6A x Z6-I: B6 planes from vectors of norm -2, -4
and -6 (before -2, -4), B3 lines A2(-k) with k <= 4 and majorant <= 16 (before k <= 3, <= 12):
9841 planes and 163 lines, never computed. Stages (each checkpointed in local/core35/z6i, nice it):

  sig     block signatures (core_twentyseven.block_signature, twist I) of every plane and line;
          one representative per signature (same short glue-class data => same root count)
  roots   root system of Gamma_L for every pair of representatives (core_twentytwo.root_type)
  g0      g0 with levels for one pair per root-system class (core_twentyseven.g0_fast)
  build   frozen spectrum at the first consistent frame of every class with a level-1 colour
          (core_thirtytwo.build_class_point logic with the Z6-I planes)
  floors  Astra's criterion (b): exact k_Y floor with n_Q >= 3 and n_u >= 3 (core_thirty.floor,
          need = ("Q", "u")), every embedding of core_thirtytwo.embeddings, both readings
  quant   (b) with integer charges for every free colour singlet (no free fractional charges)
  detail  readings with (b) <= 1.7: minimiser, five-type floor, free charges, criterion (c)

    python scripts/core35_z6i_census.py sig|roots|g0|build|floors|quant|detail|summary [args]
"""
from __future__ import annotations

import json
import sys
import time
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

OUT = Path("/home/ubuntu/work/4d-strings/local/core35/z6i")
if not OUT.parent.parent.exists():
    OUT = ROOT / "local" / "core35" / "z6i"
OUT.mkdir(parents=True, exist_ok=True)
(OUT / "points").mkdir(exist_ok=True)
SUMMARY = ROOT / "tests" / "data" / "core35_z6i.json"


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def _tup(rows):
    return tuple(tuple(int(x) for x in r) for r in rows)


def _jsonl(path: Path) -> list:
    return [json.loads(x) for x in path.read_text().splitlines()] if path.exists() else []


def sig() -> None:
    from strings4d import core_twentyseven as c27
    from strings4d import core_twentytwo as c22

    path = OUT / "signatures.json"
    if path.exists():
        return
    t = time.time()
    p_old = {c22._rowkey(__import__("numpy").array(r)) for _, r in c22.b6_planes()}
    l_old = {c22._rowkey(__import__("numpy").array(r)) for _, r in c22.b3_lines()}
    planes = c22.b6_planes((-2, -4, -6))
    lines = c22.b3_lines(4, 16)
    log("planes", len(planes), "lines", len(lines), round(time.time() - t))
    out = {}
    for blk, items, old in (("B3", lines, l_old), ("B6", planes, p_old)):
        cls: dict = {}
        for n, (tag, rows) in enumerate(items):
            s = repr(c27.block_signature(blk, rows, twist="I", key=c22.KEY))
            e = cls.setdefault(s, {"rep": [list(r) for r in rows], "tag": tag, "count": 0,
                                   "old": 0})
            e["count"] += 1
            e["old"] += c22._rowkey(__import__("numpy").array(rows)) in old
            if n % 500 == 0:
                log(blk, n, len(cls), round(time.time() - t))
        out[blk] = list(cls.values())
        log(blk, "classes", len(cls))
    path.write_text(json.dumps(out))


def roots(part: str | None = None) -> None:
    from strings4d import core_twentytwo as c22

    s = json.loads((OUT / "signatures.json").read_text())
    pairs = [(i, j) for i in range(len(s["B6"])) for j in range(len(s["B3"]))]
    if part:
        k, n = map(int, part.split("/"))
        pairs = pairs[k::n]
        path = OUT / f"roots-{k}.jsonl"
    else:
        path = OUT / "roots.jsonl"
    done = {(r["i"], r["j"]) for p in OUT.glob("roots*.jsonl") for r in _jsonl(p)}
    t = time.time()
    with path.open("a") as fh:
        for i, j in pairs:
            if (i, j) in done:
                continue
            rt, det = c22.root_type(_tup(s["B6"][i]["rep"]), _tup(s["B3"][j]["rep"]))
            fh.write(json.dumps({"i": i, "j": j, "roots": [list(x) for x in rt],
                                 "det": det}) + "\n")
            fh.flush()
    log("roots done", len(pairs), round(time.time() - t))


def classes() -> list:
    """Root-system classes (roots, det) -> weight (number of planes x lines) and first pair."""
    s = json.loads((OUT / "signatures.json").read_text())
    rows = [r for p in sorted(OUT.glob("roots*.jsonl")) for r in _jsonl(p)]
    cls: dict = {}
    for r in sorted(rows, key=lambda r: (r["i"], r["j"])):
        key = json.dumps([r["roots"], r["det"]])
        w = s["B6"][r["i"]]["count"] * s["B3"][r["j"]]["count"]
        old = s["B6"][r["i"]]["old"] * s["B3"][r["j"]]["old"]
        e = cls.setdefault(key, {"roots": r["roots"], "det": r["det"], "weight": 0, "old": 0,
                                 "pair": [r["i"], r["j"]]})
        e["weight"] += w
        e["old"] += old
    from strings4d import core_twentytwo as c22

    out = sorted(cls.values(), key=lambda e: -e["weight"])
    for e in out:      # stable label: root system + det (the class key)
        nm = c22.root_name(tuple(tuple(x) for x in e["roots"])) if e["roots"] else "none"
        e["label"] = "z-" + nm.replace(" + ", "+").replace("^", "x") + f"-d{e['det']}"
    return out


def g0() -> None:
    from strings4d import core_twentyseven as c27
    from strings4d import core_twentytwo as c22

    s = json.loads((OUT / "signatures.json").read_text())
    path = OUT / "g0.json"
    have = {e["label"]: e for e in json.loads(path.read_text())} if path.exists() else {}
    cls = classes()
    for e in cls:
        if e["label"] in have and have[e["label"]]["roots"] == e["roots"]:
            e.update(have[e["label"]])
            continue
        t = time.time()
        i, j = e["pair"]
        name = c22.register(f"Z6I-{e['label']}", _tup(s["B6"][i]["rep"]), _tup(s["B3"][j]["rep"]))
        g = c27.g0_fast(name)
        e["g0"] = {"factors": [[ty, round(float(lv), 3)] for ty, lv in g["factors"]],
                   "u1": g["u1"]}
        e["g0_seconds"] = round(time.time() - t, 1)
        log(e["label"], e["roots"], e["det"], e["g0"], e["g0_seconds"])
        have[e["label"]] = e
        path.write_text(json.dumps(list(have.values())))
    path.write_text(json.dumps(cls))


def build_one(label: str, b6: tuple, b3: tuple, max_frames: int = 40) -> dict:
    """core_thirtytwo.build_class_point for a Z6-I point (core_twentytwo.build_point format)."""
    import tempfile

    from strings4d import core_seventeen as c17
    from strings4d import core_thirtytwo as c32
    from strings4d import core_twenty as ct
    from strings4d import core_twentytwo as c22

    name = c22.register(f"Z6I-{label}", b6, b3)
    sf = c17.shift_frame(name, c22.KEY)
    tried = []
    for fl in range(len(sf["choices"])):
        for so in range(len(c17.shift_vector(name, c22.KEY, fl)["solutions"])):
            if len(tried) >= max_frames:
                return {"error": "no consistent frame", "tried": tried}
            which = (fl, so)
            if not all(c17.n0_new(name, k, c22.KEY, which) for k in (1, 2)):
                continue
            chk = c32.frame_checks(name, which)
            if not chk["integer"]:
                tried.append([fl, so, "non-integer"])
                continue
            d = c22.build_point(name, which)
            with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
                json.dump(d, fh)
            ct.use_data(fh.name)
            pb = ct.point_b()
            an = ct.anomalous()
            cub = c32._cubic_anomalies(pb, ct)
            chk.update(central=bool(an["central"]), norm=str(an["norm"]),
                       cubic_zero=all(x == 0 for x in cub),
                       sectors=dict(Counter(str(t) for _, t, _ in pb["states"])))
            if not (chk["central"] and chk["cubic_zero"]):
                tried.append([fl, so, "inconsistent", chk])
                continue
            d["checks"], d["tried"] = chk, tried
            d["rep"] = [list(map(list, b6)), list(map(list, b3))]
            return d
    return {"error": "no consistent frame", "tried": tried}


def selected() -> list:
    from strings4d import core_thirtytwo as c32

    cls = json.loads((OUT / "g0.json").read_text())
    return [e for e in cls if "g0" in e and c32.has_level1_colour(e["g0"])]


def build(args: list) -> None:
    s = json.loads((OUT / "signatures.json").read_text())
    sel = selected()
    if args and args[0].startswith("part="):
        k, n = map(int, args[0][5:].split("/"))
        sel = sel[k::n]
    elif args:
        sel = [e for e in sel if e["label"] in args]
    for e in sel:
        p = OUT / "points" / f"{e['label']}.json"
        if p.exists():
            continue
        t = time.time()
        i, j = e["pair"]
        try:
            d = build_one(e["label"], _tup(s["B6"][i]["rep"]), _tup(s["B3"][j]["rep"]))
        except Exception as ex:  # record and go on
            d = {"error": repr(ex)}
        d["label"], d["seconds"] = e["label"], round(time.time() - t, 1)
        p.write_text(json.dumps(d))
        log(e["label"], d.get("which"), d.get("checks"), d.get("error"), d["seconds"])


NODE_CAP = 20000


def floors(args: list) -> None:
    from strings4d import core_thirty as c30
    from strings4d import core_thirtytwo as c32

    path = OUT / "floors.jsonl"
    done = {json.dumps([r["label"], r["emb"], r["conj"]]) for r in _jsonl(path)}
    pts = sorted((OUT / "points").glob("z-*.json"))
    if args:
        pts = [p for p in pts if p.stem in args]
    real_load = c32.load
    for pth in pts:
        d = json.loads(pth.read_text())
        if "error" in d:
            continue
        c32.load = real_load
        try:
            embs = c32.embeddings(pth)
        except Exception as ex:
            with path.open("a") as fh:
                fh.write(json.dumps({"label": pth.stem, "emb": None, "conj": None,
                                     "error": repr(ex)}) + "\n")
            continue
        c32.load = lambda _p: None
        seen = set()
        for (a, b), i3, al, il in embs:
            pt = c32.gen_point(pth, a, b, al, i3, il)
            key = c32.problem_key(pt)
            if key in seen:
                continue
            seen.add(key)
            for p, conj in ((pt, False), (c30.conjugate(pt), True)):
                k = json.dumps([pth.stem, [i3, il], conj])
                if k in done:
                    continue
                t = time.time()
                rec = {"label": pth.stem, "emb": [i3, il], "conj": conj}
                for nm, need in (("Q", ("Q",)), ("Qu", ("Q", "u"))):
                    try:
                        r = c30.floor(p, 3, max_nodes=NODE_CAP, need=need)
                        rec[nm] = None if r.get("exact") is None else str(r["exact"])
                    except RuntimeError:
                        rec[nm] = "capped"
                    if rec[nm] is None:
                        break
                rec["seconds"] = round(time.time() - t, 1)
                with path.open("a") as fh:
                    fh.write(json.dumps(rec) + "\n")
                log(rec)
    c32.load = real_load


def quant() -> None:
    """The Q + u^c floor with charge quantisation (core_thirty.floor quant='leptons': every
    hidden-singlet colour singlet must have an integer electric charge, i.e. no free fractional
    charges; complete below core_thirty.QUANT_CAP = 40) for every reading with a finite floor."""
    from strings4d import core_thirty as c30
    from strings4d import core_thirtytwo as c32

    path = OUT / "quant.jsonl"
    done = {json.dumps([r["label"], r["emb"], r["conj"]]) for r in _jsonl(path)}
    for r in _jsonl(OUT / "floors.jsonl"):
        if r.get("Qu") in (None, "capped"):
            continue
        k = json.dumps([r["label"], r["emb"], r["conj"]])
        if k in done:
            continue
        pth = OUT / "points" / f"{r['label']}.json"
        c32.load(pth)
        rec = {"label": r["label"], "emb": r["emb"], "conj": r["conj"], "Qu": r["Qu"]}
        for (a, b), i3, al, il in c32.embeddings(pth):
            if [i3, il] != r["emb"]:
                continue
            pt = c32.gen_point(pth, a, b, al, i3, il)
            p = c30.conjugate(pt) if r["conj"] else pt
            if str(c30.floor(p, 3, need=("Q", "u"))["exact"]) != r["Qu"]:
                continue
            try:
                rq = c30.floor(p, 3, quant="leptons", need=("Q", "u"), max_nodes=200000)
                rec["Qu_quant"] = None if rq.get("exact") is None else str(rq["exact"])
            except RuntimeError:
                rec["Qu_quant"] = "capped"
            break
        with path.open("a") as fh:
            fh.write(json.dumps(rec) + "\n")
        log(rec)


def detail(budget: F = F(17, 10)) -> None:
    """For every reading with Q + u^c floor <= budget: the minimiser (verify), the five-type floor
    (capped, context), the three-family index at the minimiser, the free colour-singlet charges
    and criterion (c), a cubic Q u^c H_u among the states with weights summing to zero, Z6 and
    the exact H-momentum (core_twenty.rules_ok; Z6-I data stores r_B for every state)."""
    sys.path.insert(0, str(ROOT / "scripts"))
    import core34_criterion as crit

    from strings4d import core_thirty as c30
    from strings4d import core_thirtytwo as c32

    path = OUT / "detail.jsonl"
    done = {json.dumps([r["label"], r["emb"], r["conj"]]) for r in _jsonl(path)}
    for r in _jsonl(OUT / "floors.jsonl"):
        if r.get("Qu") in (None, "capped") or F(r["Qu"]) > budget:
            continue
        k = json.dumps([r["label"], r["emb"], r["conj"]])
        if k in done:
            continue
        pth = OUT / "points" / f"{r['label']}.json"
        c32.load(pth)
        embs = [e for e in c32.embeddings(pth) if [e[1], e[3]] == r["emb"]]
        t = time.time()
        rec = dict(r)
        for (a, b), i3, al, il in embs:
            pt = c32.gen_point(pth, a, b, al, i3, il)
            p = c30.conjugate(pt) if r["conj"] else pt
            rqu = c30.floor(p, 3, need=("Q", "u"))
            if str(rqu["exact"]) != r["Qu"]:
                continue
            v = c30.verify(p, tuple(rqu["S"]), families=3)
            st = crit.ct_states(pth, a, b, al)
            rec.update(Qu_attained=min(v["index_at_minimiser"][x] for x in ("Q", "u")) >= 3,
                       index_at_min=v["index_at_minimiser"],
                       free={f"{n},{y}": c for (n, y), c in c30.light_charges(p, v["x"]).items()},
                       cubic=crit.cubic(st, v["x"], r["conj"], crit.ct_rules),
                       cubic_z6=crit.cubic(st, v["x"], r["conj"],
                                           lambda parts: sum(t for t, _ in parts) % 6 == 0))
            try:
                fl = c30.floor(p, 3, max_nodes=20000)
                rec["full"] = None if fl.get("exact") is None else str(fl["exact"])
                if fl.get("exact") is not None:
                    vf = c30.verify(p, tuple(fl["S"]), families=3)
                    rec["full_index_at_min"] = vf["index_at_minimiser"]
            except RuntimeError:
                rec["full"] = "capped"
            break
        rec["detail_seconds"] = round(time.time() - t, 1)
        with path.open("a") as fh:
            fh.write(json.dumps(rec, default=str) + "\n")
        log(rec)


def summary() -> None:
    sigs = json.loads((OUT / "signatures.json").read_text())
    cls = json.loads((OUT / "g0.json").read_text()) if (OUT / "g0.json").exists() else classes()
    pts = {p.stem: json.loads(p.read_text()) for p in (OUT / "points").glob("z-*.json")}
    fl = [r for r in _jsonl(OUT / "floors.jsonl")]
    det = _jsonl(OUT / "detail.jsonl")
    qu = _jsonl(OUT / "quant.jsonl")
    qvals = [F(r["Qu_quant"]) for r in qu if r.get("Qu_quant") not in (None, "capped")]
    best = None
    for r in fl:
        v = r.get("Qu")
        if v not in (None, "capped"):
            best = v if best is None or F(v) < F(best) else best
    out = {"planes": sum(e["count"] for e in sigs["B6"]),
           "lines": sum(e["count"] for e in sigs["B3"]),
           "plane_signatures": len(sigs["B6"]), "line_signatures": len(sigs["B3"]),
           "pairs_computed": len([r for p in OUT.glob("roots*.jsonl") for r in _jsonl(p)]),
           "classes": [{k: e.get(k) for k in ("label", "roots", "det", "weight", "old", "g0")}
                       for e in cls],
           "built": {k: ({"error": v["error"]} if "error" in v else
                         {"which": v.get("which"), "checks": v.get("checks"),
                          "states": len(v.get("states", []))}) for k, v in pts.items()},
           "floors": fl, "detail": det, "quant": qu, "best_Qu": best,
           "best_Qu_quant": str(min(qvals)) if qvals else None,
           "quant_cap": 40}
    SUMMARY.write_text(json.dumps(out, indent=0, default=str))
    log("wrote", SUMMARY, "best Q+u", best, "classes", len(cls), "built", len(pts))


if __name__ == "__main__":
    stage, rest = sys.argv[1], sys.argv[2:]
    {"sig": lambda: sig(), "roots": lambda: roots(rest[0] if rest else None),
     "g0": lambda: g0(), "build": lambda: build(rest), "floors": lambda: floors(rest),
     "detail": lambda: detail(), "quant": lambda: quant(), "summary": lambda: summary()}[stage]()
