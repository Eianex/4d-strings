"""Astra's common criterion for Z6-I against Z6-II on every frozen point (core-34, R663-).

Author: opus-5.5-high (2026-12-17). Note: notes/core-34.md. Only the primes 2 and 3.

For every frozen point with a level-1 colour su(3) and a level-1 su(2)_L (all embeddings of
core_thirtytwo.embeddings / bal_embeddings, deduplicated by the reduced problem), in the direct
and the CP-conjugate reading:
  Q    exact k_Y floor with n_Q >= 3 only;
  Qu   exact k_Y floor with n_Q >= 3 and n_u >= 3 for the same Y (criteria a and b);
  full exact floor with all five indices >= 3 (context; only if Qu exists);
  cubic Q u^c H_u selection rules among the states at the minimiser of the Qu flat (criterion c).

    python scripts/core34_criterion.py      # writes tests/data/core34_criterion.json (~15-40 min)
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from strings4d import core_thirty as c30  # noqa: E402
from strings4d import core_thirtyfour as m  # noqa: E402
from strings4d import core_thirtytwo as c32  # noqa: E402

HERE = ROOT / "src" / "strings4d"
OUT = ROOT / "tests" / "data" / "core34_criterion.json"
CT = {"Z6-I": [("su4-Z6I", "core_twentytwo_point_e7.json"),
               ("su7-Z6I", "core_twentyfive_point_su7.json"),
               ("B-Z6I", "core_twenty_point_b.json")],
      "Z6-II": [("gepner", "core_twentyseven_point_gepner.json"),
                ("c52", "core_twentyseven_point_ps.json"),
                ("c33", "core_twentyseven_point_ps2.json"),
                ("c48", "core_twentyseven_point_ps3.json"),
                ("c49", "core_twentynine_point_c49.json")]}
BAL = {"Z6-II": ["E7", "D4+E7+E8"]}


def log(*a):
    print(*a, flush=True)


def _s(v):
    return None if v is None else str(v)


NODE_CAP = 20000
FULL_CAP = 3000    # the five-type floor is context only (core-30/32 give the complete ones)


def capped(p: c30.Point, cap: int = NODE_CAP, **kw) -> dict:
    """core_thirty.floor with a node cap; {"capped": True} if the search did not finish."""
    try:
        return c30.floor(p, 3, max_nodes=cap, **kw)
    except RuntimeError:
        return {"capped": True}


def floors(p: c30.Point) -> tuple:
    rq = capped(p, need=("Q",))
    rqu = capped(p, need=("Q", "u"))
    full = capped(p, cap=FULL_CAP) if rqu.get("exact") is not None else {}
    return rq, rqu, full


def ct_states(path, a, b, al) -> list:
    """[(w, p, q, t2, red(w) . basis, (t, rb))] at a core_twenty-format point."""
    from strings4d import core_twenty as ct

    c32.load(path)
    pb = ct.point_b()
    basis = c30.nullspace([list(a), list(b), list(al)], len(pb["fgram"].tolist()))
    out = []
    for w, t, rb in pb["states"]:
        lab = [int(2 * ct.ip(w, r) / ct.ip(r, r)) for r in (a, b, al)]
        out.append((tuple(w), *lab, [c30._dot(w, v) for v in basis], (t, rb)))
    return out


def e7_planes() -> list:
    """Untwisted plane j of every E7 state (core_twentyeight_e7.json; 0 for twisted states)."""
    from strings4d import core_twentyeight as c28

    return [int(s[1]) for s in json.loads(c28.DATA.read_text())["states"]]


def bal_states(raw: dict, colour: tuple, weak: tuple, planes: list | None = None) -> list:
    fc, ic = colour
    fw, iw = weak
    roots = [[F(x) for x in raw["roots"][fc][ic]], [F(x) for x in raw["roots"][fc][ic + 1]],
             [F(x) for x in raw["roots"][fw][iw]]]
    basis = c30.nullspace(roots, len(raw["kform"]))
    qs = ([tuple(F(x) for x in r) for r in raw["q"]] if "q" in raw
          else [tuple(F(x, 12) for x in r) for r in raw["q12"]])
    sect = {"untwisted": 0, "theta": 1, "theta2": 2, "theta3": 3, "theta4": 4}
    from strings4d import core_twentyeight as c28

    out = []
    for n, (lb, q, s) in enumerate(zip(raw["labels"], qs, raw["sectors"], strict=True)):
        k = sect.get(s, s)
        rb = None if planes is None else c28.r_b(k, planes[n])
        out.append((q, lb[fc][ic], lb[fc][ic + 1], lb[fw][iw], [c30._dot(q, v) for v in basis],
                    (k, rb)))
    return out


def cubic(states: list, x: list, conj: bool, rules) -> dict:
    typed = []
    for w, p, q, t2, red, key in states:
        y = sum((a * b for a, b in zip(red, x, strict=True)), F(0))
        typed.append((w, m.sm_kind(p, q, t2, y, conj), key))
    return m.top_cubic(typed, rules)


def ct_rules(parts):
    from strings4d import core_twenty as ct
    return ct.rules_ok(parts)


def bal_rules(parts):
    """Balanced points: Z6 sector sum, and the cubic H-momentum sum r_B = (1, 1, 1) when the
    untwisted planes are stored (E7); D4 + E7 + E8 stores no planes: Z6 only."""
    if sum(k for k, _ in parts) % 6:
        return False
    if any(rb is None for _, rb in parts):
        return True
    return [sum(rb[i] for _, rb in parts) for i in range(3)] == [1, 1, 1]


def run_reading(rec: dict, p: c30.Point, states: list, conj: bool, rules) -> dict:
    t = time.time()
    rq, rqu, full = floors(p)
    rec.update(conj=conj, Q=_s(rq.get("exact")), Qu=_s(rqu.get("exact")),
               full=_s(full.get("exact")), full_index=full.get("index"),
               capped=[k for k, r in (("Q", rq), ("Qu", rqu), ("full", full)) if r.get("capped")])
    if rqu.get("exact") is not None:
        v = c30.verify(p, tuple(rqu["S"]), families=3)
        rec["Qu_index"] = v["index"]
        rec["Qu_at_min"] = v["index_at_minimiser"]
        rec["Qu_attained"] = min(v["index_at_minimiser"][k] for k in ("Q", "u")) >= 3
        rec["cubic"] = cubic(states, v["x"], conj, rules)
    rec["seconds"] = round(time.time() - t, 1)
    log(rec)
    return rec


CKPT = Path("/home/ubuntu/work/4d-strings/local/core34")
if not CKPT.parent.exists():
    CKPT = ROOT / "local" / "core34"
CKPT = CKPT / "criterion.jsonl"


def _key(rec: dict) -> str:
    return json.dumps([rec["point"], rec["emb"], rec["conj"]])


def checkpointed(rec: dict, done: dict, fn) -> dict:
    """Resume: reuse a finished reading of the checkpoint file, else compute and append it."""
    k = _key(rec)
    if k in done:
        return done[k]
    out = fn()
    with CKPT.open("a") as f:
        f.write(json.dumps(out, default=str) + "\n")
    return out


def main():
    CKPT.parent.mkdir(parents=True, exist_ok=True)
    done = {}
    if CKPT.exists():
        for line in CKPT.read_text().splitlines():
            r = json.loads(line)
            done[_key(r)] = r
    rows = []
    real_load = c32.load
    for tw, pts in CT.items():
        for name, fn in pts:
            path = HERE / fn
            c32.load = real_load
            embs = c32.embeddings(path)
            c32.load = lambda _path: None      # same point for every embedding: keep the caches
            log(tw, name, "embeddings", len(embs))
            if not embs:
                rows.append({"twist": tw, "point": name, "emb": None, "conj": None, "Q": None,
                             "Qu": None, "full": None, "note": "no level-1 colour"})
            seen = set()
            for (a, b), i3, al, il in embs:
                pt = c32.gen_point(path, a, b, al, i3, il)
                key = c32.problem_key(pt)
                if key in seen:
                    continue
                seen.add(key)
                st = ct_states(path, a, b, al)
                for p, conj in ((pt, False), (c30.conjugate(pt), True)):
                    rec = {"twist": tw, "point": name, "emb": [i3, il], "conj": conj}
                    rows.append(checkpointed(rec, done, lambda r=rec, p=p, c=conj, s=st:
                        run_reading(dict(r), p, s, c, ct_rules)))
    c32.load = real_load
    for tw, names in BAL.items():
        for name in names:
            raw = c32.e7_raw() if name == "E7" else c32.tri_raw()
            seen = set()
            for colour, weak in c32.bal_embeddings(raw):
                pt = c32.bal_point(raw, colour, weak)
                key = c32.problem_key(pt)
                if key in seen:
                    continue
                seen.add(key)
                st = bal_states(raw, colour, weak, e7_planes() if name == "E7" else None)
                for p, conj in ((pt, False), (c30.conjugate(pt), True)):
                    rec = {"twist": tw, "point": name, "emb": [list(colour), list(weak)],
                           "conj": conj, "h_rule": name == "E7"}
                    rows.append(checkpointed(rec, done, lambda r=rec, p=p, c=conj, s=st:
                        run_reading(dict(r), p, s, c, bal_rules)))
    for r in rows:
        r["h_rule"] = r["point"] != "D4+E7+E8"     # cubic H-momentum rule applied (c)
    OUT.write_text(json.dumps(rows, indent=0, default=str))
    log("wrote", OUT, len(rows))
    log(m.criterion_summary(rows))


if __name__ == "__main__":
    main()
