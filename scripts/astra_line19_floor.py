"""R530-: finish the k_Y floor pass of R472 on the unprotected SU(3)^3 three-family pairs with
y > 0, and look for k_Y = 2 at the y = +1.21 pairs.

Usage: python scripts/astra_line19_floor.py pass SCANDIR OUT.jsonl KMAX [SECONDS] [LIMIT]
                                             [YSEL] [SKIPDIR ...]
       python scripts/astra_line19_floor.py couple OUT.jsonl KYS FLOOR.jsonl ...
       python scripts/astra_line19_floor.py quant OUT.jsonl MAXPAIRS FLOOR.jsonl ...

Runs scripts/astra_line18_floor.floor_pair (exact branch-and-bound on k_Y, every hidden factor
free to break) with cut KMAX on the y > 0 pairs of SCANDIR (same random order as R472), the
y = +1.21 pairs first. Pairs already in OUT or in any floor_*.jsonl of a SKIPDIR are skipped,
so the run resumes after an interruption. YSEL: 'all', 'hi' (y > 1) or 'lo' (y < 1).

KMAX = 41/20 (just above 2) both certifies "no k_Y < 2" and returns every k_Y = 2 solution
(19/9 = 2.11 > 41/20 is not reported).
Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/astra-line19.md.
"""

from __future__ import annotations

import itertools
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

import astra_line17_scan as A  # noqa: E402
import astra_line18_floor as F  # noqa: E402


def key(r) -> str:
    return json.dumps([r["s1"], r["p"], r["pair"]])


def todo(scandir: Path, out: Path, skipdirs: list[Path], ysel: str = "all") -> list[dict]:
    done = {key(r) for d in skipdirs for f in sorted(d.glob("floor_*.jsonl"))
            for r in A.load_jsonl(f)}
    if out.exists():
        done |= {key(r) for r in A.load_jsonl(out)}
    rows = [r for r in F.pairs(scandir) if key(r) not in done]
    if ysel == "hi":
        rows = [r for r in rows if r["y"] > 1]
    elif ysel == "lo":
        rows = [r for r in rows if r["y"] < 1]
    return sorted(rows, key=lambda r: -r["y"])      # stable: keeps the R472 order inside


def run(scandir: Path, out: Path, kmax: Fraction, budget: float, limit: int, ysel: str,
        skipdirs: list[Path]) -> int:
    t0, n = time.time(), 0
    with out.open("a") as fh:
        for r in todo(scandir, out, skipdirs, ysel):
            if time.time() - t0 > budget:
                break
            t1 = time.time()
            rec = F.floor_pair(r["s1"], r["p"], *r["pair"], kmax, limit)
            rec["y_pair"] = r["y"]
            rec["db"] = [r["db2"], r["db3"]]
            rec["seconds"] = round(time.time() - t1, 1)
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            n += 1
    return n


def couple(paths: list[Path], out: Path, kys: set[str]) -> int:
    """Rigid thresholds and running (astra_line17_hyper.full_solution) for the smallest-k_Y
    solution of every pair whose minimum is in kys; resumable."""
    import astra_line17_hyper as H
    done = {key(r) for r in A.load_jsonl(out)} if out.exists() else set()
    n = 0
    with out.open("a") as fh:
        for path in paths:
            for r in A.load_jsonl(path):
                if not r.get("sols") or r["sols"][0]["ky"] not in kys or key(r) in done:
                    continue
                sol = r["sols"][0]
                res = H.full_solution(r["s1"], r["p"], *r["pair"],
                                      {"y": sol["y"], "ky": sol["ky"]})
                fh.write(json.dumps({"s1": r["s1"], "p": r["p"], "pair": r["pair"],
                                     "y_pair": r["y_pair"], "sol": sol, "result": res}) + "\n")
                fh.flush()
                done.add(key(r))
                n += 1
    return n


def quant(paths: list[Path], out: Path, max_pairs: int = 10**9) -> int:
    """Charge audit (Quant.check) of the solutions of every pair with solutions, in increasing
    k_Y, stopping at the first one with quantised charges (no free fractional weight and no
    centre violation); resumable."""
    done = {key(r) for r in A.load_jsonl(out)} if out.exists() else set()
    n = 0
    with out.open("a") as fh:
        for path in paths:
            for r in A.load_jsonl(path):
                if not r.get("sols") or key(r) in done or n >= max_pairs:
                    continue
                t1 = time.time()
                qq = Quant(r["s1"], r["p"], *r["pair"])
                rec = {"s1": r["s1"], "p": r["p"], "pair": r["pair"], "y_pair": r["y_pair"],
                       "checked": 0, "first_ok": None, "by_ky": {}}
                for sol in sorted(r["sols"], key=lambda t: Fraction(t["ky"])):
                    res = qq.check(sol["y"])
                    rec["checked"] += 1
                    b = rec["by_ky"].setdefault(sol["ky"], {"n": 0, "free_min": None,
                                                           "viol_min": None, "sample": res})
                    b["n"] += 1
                    b["free_min"] = min(res["free"], b["free_min"] if b["free_min"] is not None
                                        else res["free"])
                    b["viol_min"] = min(res["violations"], b["viol_min"]
                                        if b["viol_min"] is not None else res["violations"])
                    if res["free"] == 0 and res["violations"] == 0:
                        rec["first_ok"] = {"ky": sol["ky"], "y": sol["y"], "audit": res}
                        break
                rec["seconds"] = round(time.time() - t1, 1)
                fh.write(json.dumps(rec) + "\n")
                fh.flush()
                done.add(key(r))
                n += 1
    return n


def summary(scandir: Path, k2dir: Path, k205: Path, k212: Path, qpaths: list[Path],
            cpl: Path, out: Path) -> dict:
    """Compact data for tests/data/astra_line19.json: per pair the best certified statement."""
    from collections import Counter
    allp = F.pairs(scandir)
    old = {key(r): r for f in sorted(k2dir.glob("floor_*.jsonl")) for r in A.load_jsonl(f)}
    lo = {key(r): r for r in A.load_jsonl(k205)}
    hi = {key(r): r for r in A.load_jsonl(k212)}
    recs = []
    for r in allp:
        k = key(r)
        row = {"s1": r["s1"], "p": r["p"], "pair": r["pair"], "y": r["y"]}
        if k in hi:                     # y = +1.21 pairs: cut 53/25 (covers 2 and 19/9)
            src, h = "k212", hi[k]
        elif k in lo:                   # cut 41/20 (covers 2)
            src, h = "k205", lo[k]
        else:                           # R472 cut 2 (strict)
            src, h = "k2", old[k]
        row["run"], row["kmax"], row["status"] = src, h.get("kmax", "2"), h["status"]
        row["min_ky"] = h["sols"][0]["ky"] if h.get("sols") else None
        row["n_sols"] = len(h.get("sols", []))
        row["split"] = h["sols"][0]["copy_split"] if h.get("sols") else None
        row["seconds"] = h.get("seconds")
        if h["status"] == "limit" and k in lo and lo[k]["status"] == "certified":
            row["certified_below"] = lo[k]["kmax"]
        recs.append(row)
    k2sols = [{"key": k, "y": h["sols"][0]["y"], "copy_split": h["sols"][0]["copy_split"]}
              for k, h in lo.items() if h.get("sols") and h["sols"][0]["ky"] == "2"]
    quant = [dict(r, src=q.stem) for q in qpaths for r in A.load_jsonl(q)]
    data = {"pairs": len(allp),
            "status": {f"{y} {run} {st}": n for (y, run, st), n in
                       Counter((round(r["y"], 2), r["run"], r["status"]) for r in recs).items()},
            "min_ky": {f"{y} {k}": n for (y, k), n in
                       Counter((round(r["y"], 2), r["min_ky"]) for r in recs).items()},
            "records": recs,
            "k2_solutions": k2sols,
            "quant": [{k: v for k, v in r.items()} for r in quant],
            "couple": A.load_jsonl(cpl) if cpl.exists() else []}
    extra = cpl.parent / "v3715.out"
    if extra.exists():
        data["r534"] = A.load_jsonl(extra)[-1]
    out.write_text(json.dumps(data, indent=0) + "\n")
    return {"pairs": data["pairs"], "status": data["status"], "min_ky": data["min_ky"]}


def main():
    if sys.argv[1] == "summary":
        a = [Path(x) for x in sys.argv[2:]]
        print(summary(a[0], a[1], a[2], a[3], a[4:-2], a[-2], a[-1]))
        return
    if sys.argv[1] == "quant":
        paths = [Path(x) for x in sys.argv[4:]]
        print(quant(paths, Path(sys.argv[2]), int(sys.argv[3])))
        return
    if sys.argv[1] == "couple":
        paths = [Path(x) for x in sys.argv[4:]]
        print(couple(paths, Path(sys.argv[2]), set(sys.argv[3].split(","))))
        return
    stage, scandir, out, kmax = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]), \
        Fraction(sys.argv[4])
    a = sys.argv[5:]
    budget = float(a[0]) if a else 3600
    limit = int(a[1]) if len(a) > 1 else 100000
    ysel = a[2] if len(a) > 2 else "all"
    skip = [Path(x) for x in a[3:]]
    if stage == "pass":
        print(run(scandir, out, kmax, budget, limit, ysel, skip))



# ---------------------------------------------------------------------------------------------
# Charge quantisation (the test of scripts/astra_line20_audit.py, R570-R571) with the spectrum
# cached per pair and integer arithmetic, so that every solution subspace can be audited.


class Quant:
    """Per pair: the net chiral weights, their integer forms W (p.v = W v / SCALE) and the
    fundamental coweights of colour and of every hidden factor."""

    def __init__(self, s1, p, c, w):
        import astra_line20_audit as AU

        import strings4d.three_family_point as T
        from strings4d.hidden_neutral_scan import (
            UntwistedData,
            chiral_weights_fast,
            net_spectrum_fast,
            weight_matrix,
        )
        from strings4d.hidden_shift_scan import shift_coordinates
        mo = A._model()
        _, b1, g1, _ = mo
        ts, facs = A.setup_point(tuple(s1), tuple(tuple(x) for x in p))
        total = net_spectrum_fast(mo, shift_coordinates(mo, ts), UntwistedData(mo))
        wts = chiral_weights_fast(total, weight_matrix(g1, b1))
        self.c, self.w, self.facs = c, w, facs
        self.hidden = [i for i in range(len(facs)) if i not in (c, w)]
        self.left = [k for k, v in wts.items() if v > 0]
        self.wts = wts
        self.sc = T.SCALE
        self.wl = np.array([np.array(k) @ T.LF for k in self.left], dtype=object)
        self.wall = {k: np.array(k) @ T.LF for k in wts}
        self.alpha = [Fraction(int(x), T.SCALE) for x in facs[w].simple[0]]
        self.roots = {i: [np.array(r) @ T.LF for r in facs[i].simple] for i in range(len(facs))}
        self.cw = {i: AU.coweights(facs[i]) for i in [c] + self.hidden}
        # phases p.omega of every left weight for every coweight (exact)
        self.ph = {i: [self._dots(om) for om in self.cw[i]] for i in self.cw}

    def _dots(self, v) -> list[Fraction]:
        return [sum((int(a) * b for a, b in zip(row, v, strict=True) if a and b),
                    Fraction(0)) / self.sc for row in self.wl]

    def check(self, y) -> dict:
        y = [Fraction(t) for t in y]
        unbroken = [i for i in self.hidden
                    if all(sum((int(a) * b for a, b in zip(r, y, strict=True) if a and b),
                               Fraction(0)) == 0 for r in self.roots[i])]
        q = [a + b / 2 for a, b in zip(y, self.alpha, strict=True)]
        qem = self._dots(q)
        conf = [self.c] + unbroken
        frac = [n for n, x in enumerate(qem) if x.denominator != 1]
        free = [n for n in frac if all(ph[n].denominator == 1 for i in conf
                                       for ph in self.ph[i])]
        per = []
        for i in conf:
            seen = set()
            for ph in self.ph[i]:
                den = max([x.denominator for x in ph] + [1])
                for j in range(den):
                    seen.add(tuple((j * x) % 1 for x in ph))
            per.append(list(seen))
        target = [x % 1 for x in qem]
        best = None
        for combo in itertools.product(*per):
            bad = sum(1 for n, t in enumerate(target)
                      if (t - sum(x[n] for x in combo)) % 1 != 0)
            if best is None or bad < best:
                best = bad
                if bad == 0:
                    break
        return {"unbroken": unbroken, "fractional": len(frac), "free": len(free),
                "free_charges": sorted({str(qem[n]) for n in free}), "violations": best}


if __name__ == "__main__":
    main()
