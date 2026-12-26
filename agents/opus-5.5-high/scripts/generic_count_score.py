# ruff: noqa: E501
"""At which degree does an R-symmetric set have everything at once: F = 0 solvable, every extra pair massive, a light H_u with a top (task generic-count).

W = 0 at every degree on these sets, so the masses, the zeros of F and the top are the only things that depend on the degree.  Ranks with random coefficients on every hidden invariant.
Per set: degree from which F = 0 is solvable and stays so; for each kind of extra pair the number of vevs at which the last mass appears; for every class of H_u the conditions to
have one light, the first number of vevs of a coupling to light Q and u, and the rank of the up matrix.
Run: python FILE LABELS.pkl SETS.pkl OUT.json DEGREE MOST [safe]     safe: only sets without couplings of dimension 4 that make the proton decay
"""

import json
import pickle
import sys
import time
from collections import Counter

import numpy as np
from generic_count_lib import Model, reduce
from generic_count_matter import Matter, rank
from generic_count_point import dflat
from generic_count_protect import safe
from generic_count_rank import gauge, system, test
from generic_count_sets import Count


class Free(Matter):
    """Masses with free coefficients (F = 0 not imposed: these fields do not enter the F equations)."""

    def __init__(self, labels, names, top, seed=1):
        from generic_count_rank import Terms

        self.t = Terms(labels, 0, names)
        self.rng = np.random.default_rng(seed)
        self.x = np.exp(self.rng.normal(0, 0.3, len(names)) + 1j * self.rng.uniform(-np.pi, np.pi, len(names)))
        self.a = {}


def score(labels, ct, on, top):
    m = ct.m
    nm = [m.c.name[ct.neu[i]] for i in on]
    mt = Free(labels, nm, top)
    t = mt.t
    mons, sizes = system(t, top)
    ins = gauge(t, np.random.default_rng(5))[1]
    d = [test(t, mons, sizes, k, np.random.default_rng(1)) for k in range(3, top + 1)]
    bad = [x[2] - x[1] for x in d]
    first = next((k + 3 for k in range(len(bad)) if not any(bad[k:])), None)
    b = m.lattice(ct.neu[on])
    lost, light = ct.massless(b)
    out = {"vevs": nm, "too many conditions by degree": dict(enumerate(bad, 3)), "solvable from": first, "flat": t.n - ins - d[-1][1], "massless by classes": {k: v for k, v in lost.items() if v}, "never": {}, "masses": {}}
    mats = {}
    for k, (r, c) in ct.blocks.items():
        a, low = mt.tensor((r, c), top - 2)
        mats[k] = a
        want = len(r) - (len(ct.gold.get(t.c.type[r[0]], [])) if k not in ("8", "W") else 0) - lost[k]
        # entries that positive powers of the vevs can reach
        pat = np.array([[mt.rng.normal() if ct.vevs(on, m.gauge[i] + m.gauge[j]) is not None and reduce(b, m.x[i] + m.x[j]) == reduce(b, m.t) else 0 for j in c] for i in r])
        out["never"][k] = max(0, want - rank(pat))
        want -= out["never"][k]
        got = next((n for n in range(top - 1) if rank(np.where(low <= n, a, 0)) >= want), None) if want else 0
        out["masses"][k] = {"last mass, vevs": got, "missing": 0 if got is not None else want - rank(a)}
    st = {}
    for j, ty in enumerate(t.c.type):
        st.setdefault(ty, []).append(j)
    # light Q and u from the mass matrices
    null = lambda a, n: np.linalg.svd(a)[2][rank(a) :].conj() if a is not None else np.eye(n)  # noqa: E731
    lq, lu = null(mats.get("Q"), len(st["Q"])), null(mats.get("u"), len(st["u"]))
    y, low = mt.tensor((st["Q"], st["u"], st["H"]), min(top - 3, 6))
    red = lambda v: reduce(b, v)  # noqa: E731
    rows = {}
    lcl = Counter(red(m.x[j]) for j in ct.blocks["L"][1])
    for i, j in enumerate(st["H"]):
        rows.setdefault(red(m.x[j]), []).append(i)
    out["higgs"] = []
    for v, ix in rows.items():
        part = lcl[red(m.t - np.array(v))]
        w = mt.rng.normal(size=len(ix))
        rk = lambda n, ix=ix, w=w: rank(np.einsum("abc,ia,jb,c->ij", np.where(low <= n, y, 0)[:, :, ix], lq, lu, w), np.abs(y).max())  # noqa: E731
        ranks = {n: rk(n) for n in range(min(top - 3, 6) + 1)}
        out["higgs"].append({"conditions": max(0, part - len(ix) + 1), "top at vevs": next((n for n, z in ranks.items() if z), None), "up rank": max(ranks.values())})
    return out


def main(labels, sets, out, top, most, only=""):
    t0 = time.time()
    ct = Count(Model(labels))
    res = pickle.load(open(sets, "rb"))
    extra = lambda r: sum(v for k, v in r["massless"].items() if k != "L")  # noqa: E731
    good, n = [], 0
    for r in res:  # equations that no product of positive powers can feed do not count
        if -8 <= r["excess"] < 0:
            k = ct.count(r["on"], ct.m.lattice(ct.neu[r["on"]]), positive=True)
            r["excess"], r["F"], r["relations"] = k["D-flat"] - k["F"] + k["relations"], k["F"], k["relations"]
            n += r["excess"] >= 0
    print("sets that gain excess >= 0 because some equations can never be fed", n, f"{time.time() - t0:.0f} s", flush=True)
    n = 0
    for r in res:
        if r["excess"] < 0 or r["massless"]["L"] > 1 or r["U1"][0]:
            continue
        if "safe" not in r:
            b = ct.m.lattice(ct.neu[r["on"]])
            r["safe"] = safe(ct.m, b, ct.massless(b)[1])
        if only and (r["safe"] is None or min(r["safe"][:2])):
            continue
        n += 1
        if dflat(ct, r["on"]):  # the scan used only the Cartan charges
            good.append(r)
    good.sort(key=lambda r: (extra(r), -r["excess"], len(r["on"])))
    print(len(res), "sets,", n, "with excess >= 0 and at most one light pair by classes; with D = 0 for every hidden generator", len(good), f"{time.time() - t0:.0f} s", flush=True)
    rows = []
    for r in good[: int(most)]:
        s = score(labels, ct, r["on"], int(top)) | {"excess": r["excess"], "safe": r["safe"], "unbroken hidden generators": r["unbroken"], "order of the protector": r.get("protector")}
        rows.append(s)
        if len(rows) % 10 == 0:
            print("  ", len(rows), f"{time.time() - t0:.0f} s", flush=True)
            json.dump(rows, open(out, "w"))
    json.dump(rows, open(out, "w"))
    key = lambda s: (s["solvable from"] or 99, sum(s["massless by classes"].get(k, 0) + s["never"][k] + v["missing"] for k, v in s["masses"].items() if k != "L"))  # noqa: E731
    for s in sorted(rows, key=key)[:30]:
        print(len(s["vevs"]), "vevs, F solvable from", s["solvable from"], "| flat", s["flat"], "| excess", s["excess"], "| no mass by classes", s["massless by classes"], "or by signs", {k: v for k, v in s["never"].items() if v}, "| last mass (vevs)", {k: v["last mass, vevs"] if not v["missing"] else f"-{v['missing']}" for k, v in s["masses"].items()},
              "| H_u (conditions, top at vevs, rank)", [(h["conditions"], h["top at vevs"], h["up rank"]) for h in s["higgs"]], "| safe", s["safe"], flush=True)
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main(*sys.argv[1:])
