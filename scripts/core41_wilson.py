"""core-41 (R760-R764): can the six R714 spectator Wilson lines of D4 + E8^2 be made consistent?

Writes tests/data/core41.json (about 30 minutes on one core; the p = 3 exhaustive scans
dominate), then adds the R764 gauge-algebra samples (about one hour).
Usage: python scripts/core41_wilson.py && python scripts/core41_wilson.py --g0
"""

from __future__ import annotations

import itertools
import json
import time

import numpy as np

from strings4d import core_fortyone as c41
from strings4d import core_thirtysix as c36


def modules_of(p: int, f: tuple, limit: int | None = None, seed: int = 1) -> list:
    """Isotropic cyclic modules F_p[sigma](a + m), m in (M/pM)^ss (all, or a seeded sample)."""
    sp_ = c41.full_space(p, f)
    s, gr, vb = sp_["sigma"], sp_["gram"], sp_["basis"]
    rng = np.random.default_rng(seed)
    gens = itertools.product(range(p), repeat=len(s) - 1)
    if limit is not None:
        gens = (tuple(rng.integers(0, p, size=len(s) - 1)) for _ in range(40 * limit))
    out, seen = [], set()
    for rest in gens:
        v = np.array((1, *rest), dtype=np.int64)
        orb = [v]
        for _ in range(5):
            orb.append((orb[-1] @ s) % p)
        q = np.array(orb)[:4] @ gr @ v
        if np.any(q % p) or (p == 2 and q[0] % 4):
            continue
        mo = c41._rref_mod(orb, p)
        if mo in seen:
            continue
        seen.add(mo)
        out.append(np.array(mo, dtype=np.int64) @ vb)
        if limit is not None and len(out) >= limit:
            break
    return out


def main() -> None:
    out: dict = {"gamma": c41.gamma_consistency(), "lines": {}, "all_lines": {}}
    for p in (2, 3):
        for f in c41.W_LINES[p]:
            t0 = time.time()
            rec: dict = {"single": c41.single_lines(p, f)}
            comp = c41.completions(p, f)
            rec["C"] = {"dim_C": comp["dim_C"], "lambda": comp["lambda"],
                        "groups": [{"dim": g["dim"], "b1": g["b1"],
                                    "stable": sum(1 for x in c41.neighbours(g["U"], p)
                                                  if x["g_stable"])} for g in comp["groups"]]}
            rec["extended_C"] = len(c41.isotropic_submodules(p, f))
            fs = c41.full_scan(p, f)
            rec["full"] = {k: v for k, v in fs.items() if k != "stable"}
            rec["full"]["stable"] = len(fs["stable"])
            sample = modules_of(p, f, limit=None if p == 2 else 12)
            rec["sample"] = [{"U": u.tolist(), "perm": c41.sigma_on_complements(u, p),
                              "b1": c41.b1_after(u, p)} for u in sample]
            rec["seconds"] = round(time.time() - t0)
            out["lines"][str(f)] = rec
            print(p, f, rec["full"], rec["seconds"], flush=True)
            c41.DATA.write_text(json.dumps(c41.to_json(out), indent=1))
    # every sigma-stable character line of the spectator E8 (not only the six of R714)
    pt = c41.point()
    t = c36.e8_data(pt["spec"])["T"]
    alg = c36.e8_algebra(pt["spec"])
    for p in (2, 3):
        lines = set()
        for v in itertools.product(range(p), repeat=8):
            if any(v) and any(np.all((t @ np.array(v) - lam * np.array(v)) % p == 0)
                              for lam in range(1, p)):
                lines.add(c36._rref([v], p))
        for w in sorted(lines):
            f = tuple(int(x) for x in w[0])
            t0 = time.time()
            fs = c41.full_scan(p, f)
            mask = np.all((alg["coords"] @ np.array(w).T) % p == 0, axis=1)
            ty = c36.algebra_type(alg, c36.joint_fixed(alg, mask))
            a = np.array(f) @ pt["fund"]
            out["all_lines"][f"{p}:{f}"] = {
                "a2_mod": int(a @ pt["gm"] @ a) % (4 if p == 2 else 3),
                "modules": fs["modules"], "by_dim": fs["by_dim"], "b1": fs["b1"],
                "stable": len(fs["stable"]),
                "stable_groups": len({tuple(map(tuple, x["U"])) for x in fs["stable"]}),
                "fix_algebra": ty,
                "r714": f in c41.W_LINES[p], "seconds": round(time.time() - t0)}
            print(p, f, out["all_lines"][f"{p}:{f}"], flush=True)
            c41.DATA.write_text(json.dumps(c41.to_json(out), indent=1))


def g0_samples(per_line: int = 4) -> None:
    """R764: for every spectator line WITH consistent completions, the gauge algebra g0 (with
    levels) of a few consistent Wilson-line models (evenly spaced in the sorted list of stable
    groups): does any of them carry a new level-1 colour?"""
    out = json.loads(c41.DATA.read_text())
    res: dict = {}
    for key, rec in out["all_lines"].items():
        if not rec["stable"]:
            continue
        p, f = int(key[0]), tuple(int(x) for x in key[3:-1].split(","))
        t0 = time.time()
        fs = c41.full_scan(p, f)
        vb = c41.full_space(p, f)["basis"]
        st = fs["stable"]
        picks = sorted({int(i * (len(st) - 1) / max(1, per_line - 1)) for i in range(per_line)})
        rows = []
        for i in picks:
            ub = np.array(st[i]["U"], dtype=np.int64) @ vb
            nb = next(x for x in c41.neighbours(ub, p) if x["anti"] == tuple(st[i]["anti"]))
            cs = c41.consistency(nb)
            g = c41.g0_of(c41.modules(nb, key))
            rows.append({"dim": len(st[i]["U"]), "consistent": cs["ok"], "roots": g["roots"],
                         "g0": [[t, float(lv)] for t, lv in g["g0"]["factors"]]})
        res[key] = {"rows": rows, "seconds": round(time.time() - t0)}
        print(key, rows, res[key]["seconds"], flush=True)
        out["g0_samples"] = res
        c41.DATA.write_text(json.dumps(c41.to_json(out), indent=1))


if __name__ == "__main__":
    import sys

    if "--g0" in sys.argv:
        g0_samples()
    else:
        main()
