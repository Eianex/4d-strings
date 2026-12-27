# ruff: noqa: E501, E741
"""Screen of every stored set of vevs of T3: cubic top and bottom of the light states against cubic Q d L, u d d, L L e (task t3-screen).

No new draws.  Lists: data/t3_*.json of the repository and the scan lists of t3-proton and t3-point-a, that were left in /tmp (named below; a missing list is skipped and said).
Per set: classes of the charges modulo the vevs (k_masses.Vacuum), light = not paired in W at any order, families = light minus the pairs that K joins (t3_proton_rules.families).
For every class of light H_u whose partner is light: are the cubic terms Q u H_u, Q d H_d, Q d L, u d d, L L e among light classes?  A choice of light Higgs is not another universe: a set counts once.
Then, for the sets left, the exact reason of failure from the cubic F and the exact cubic masses (reason()).
Run: python FILE OUT.json [CACHE.jsonl]
"""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model
from t3_proton_cubic import Cubic
from t3_proton_rules import families

TMP = [("proton scan", f"/tmp/t3-proton/scan_{f}.json", "S") for f in ("gen", "none", "z2", "all", "z3", "z31")] + [("order 3 scan", "/tmp/t3-point-a/lvl0.json", "S"), ("order 2 scan", "/tmp/t3-point-a/two7.json", 3)]
STEPS = ("stored sets", "every extra pair can be heavy (W or K)", "a light Higgs pair with mu only in K", "cubic top", "cubic bottom with the same Higgs pair", "no cubic Q d L", "no cubic u d d")
# names of the neutral fields that enter the cubic masses of d and doublets
NU, NB, A, B, C, M, N = (250, 279, 396, 193, 75), (129, 455), (333, 422), (107, 205), 255, (463, 404), {44, 88, 91, 15}


class Fast(km.Vacuum):
    """k_masses.Vacuum with all the classes reduced at once."""

    first = ()

    def cl(self, v):
        t = v if type(v) is tuple else tuple(np.asarray(v, dtype=np.int64).tolist())
        if not hasattr(self, "memo"):
            keys = list({tuple(map(int, x)) for l in (*self.x.values(), *self.gold.values()) for x in l} | set(self.first))
            self.memo = dict(zip(keys, map(tuple, km.reduce(self.b, np.array(keys, np.int64)).tolist()), strict=True))
        if t not in self.memo:
            self.memo[t] = tuple(km.reduce(self.b, np.array(t, np.int64))[0].tolist())
        return self.memo[t]


def stored():
    out, D, lost = {}, km.DATA, []
    put = lambda S, src: out.setdefault(tuple(sorted(int(i) for i in S)), src)  # noqa: E731
    read = lambda f: json.loads((D / f).read_text())  # noqa: E731
    for k, v in read("t3_small_vacua.json").items():
        if "point" in v:
            put(v["S"], "vacuum " + k)
    for k, v in read("t3_point_vacua.json").items():
        put(v["S"], "vacuum " + k)
    for k, v in read("t3_small_open.json").items():
        put(v["S"], "open " + k)
    for v in read("t3_point_sets.json").values():
        put(v["S"], "count")
    for k, v in read("t3_vacuum_points.json").items():
        put([i for i in v.get("point", v) if str(i).isdigit()], "vacuum " + k)
    for f in ("t3_proton_sets", "t3_small_list", "t3_small_scan"):
        for r in read(f + ".json")["sets"]:
            put(r["S"], f)
    d = read("t3_vacuum_sets.json")
    put(d["A torus"], "A torus")
    for k in ("one-pair", "two-pair", "exact"):
        for S in d[k]:
            put(S, k)
    for r in d["transverse"]:
        put(r["S"], "transverse")
    for name, f, k in TMP:
        if Path(f).exists():
            for r in json.loads(Path(f).read_text()):
                put(r[k], name)
        else:
            lost.append(f)
    return out, lost


class Screen:
    def __init__(self):
        km.Vacuum = Fast
        self.m = m = Model(km.DATA / "t3_vacuum_table.json.gz")
        c = Cubic(m)
        rs = [[int(6 * Fraction(x)) for x in v] + [0] * 10 for v in m.d["colour and weak"]]
        self.pv = {i: tuple(int(x) for x in km.project(m.v[i], m.lab[i], *rs)) for i in range(len(m.v)) if c.kind.get(i)}
        Fast.first = tuple(self.pv.values())
        self.trip = defaultdict(set)
        for t in c.terms:
            if all(i in c.head for i in t):
                h = tuple(sorted((c.head[i] for i in t), key=lambda i: ("QudeLHDfn".find(c.kind[i][0]), i)))
                self.trip["".join(c.kind[i] for i in h)].add(h)

    def __call__(self, S):
        v = km.table_model(self.m, list(S))
        p, f = v.pairs(), families(v)
        r = {"heavy": all(x["massless in W"] == x["mass from K"] for x in p.values()), "content": {k: x["massless in W"] for k, x in p.items() if x["massless in W"]}, "choices": []}
        l = f if f else v.light
        cl = {h: v.cl(self.pv[h]) for k in ("QuH", "QdL", "udd", "eLL") for t in self.trip[k] for h in t}
        for hu in v.light["H"]:
            hd = v.cl([-a for a in hu])
            if hd not in v.light["L"]:
                continue
            rest = Counter(l["L"])
            if f is None:
                rest[hd] -= 1
                rest = +rest
            two = lambda x, a, b: cl[a] != cl[b] or x[cl[a]] > 1  # noqa: E731
            r["choices"].append({
                "top": [t for t in self.trip["QuH"] if cl[t[0]] in l["Q"] and cl[t[1]] in l["u"] and cl[t[2]] == hu],
                "bottom": [t for t in self.trip["QdL"] if cl[t[0]] in l["Q"] and cl[t[1]] in l["d"] and cl[t[2]] == hd],
                "QdL": [t for t in self.trip["QdL"] if cl[t[0]] in l["Q"] and cl[t[1]] in l["d"] and cl[t[2]] in rest],
                "udd": [t for t in self.trip["udd"] if cl[t[0]] in l["u"] and cl[t[1]] in l["d"] and cl[t[2]] in l["d"] and two(l["d"], t[1], t[2])],
                "LLe": [t for t in self.trip["eLL"] if cl[t[0]] in l["e"] and cl[t[1]] in rest and cl[t[2]] in rest and two(rest, t[1], t[2])],
            })  # fmt: skip
        return r


def depth(r):
    """Number of STEPS passed in a row (1 = only stored)."""
    ok = lambda f: any(f(x) for x in r["choices"])  # noqa: E731
    tests = [r["heavy"], bool(r["choices"]), ok(lambda x: x["top"]), ok(lambda x: x["top"] and x["bottom"]), ok(lambda x: x["top"] and x["bottom"] and not x["QdL"]), ok(lambda x: x["top"] and x["bottom"] and not x["QdL"] and not x["udd"])]
    n = 1
    while n <= len(tests) and tests[n - 1]:
        n += 1
    return n


def reason(S, x):
    """Why a set that passes by classes fails exactly.  Cubic F: vb1 nu_1 = vb1 nu_2 = 0 (fields 333, 422).  Cubic masses, doublet bottom: D33, D119: s0 M_i + delta_i nu_3 = 0 with C = nu_1 = nu_2 = 0."""
    S = set(S)
    if not S & {396, 193, 75} and S & {250, 279} and 129 in S:
        return "F = 0 removes the neutrino vev"
    if all(t[0] == 155 for t in x["bottom"]):
        same = any(t[0] == 155 for t in x["top"])
        return "left: whole third family" if same else "left: bottom of the third Q, top of another Q"
    assert 396 in S and not S & {250, 279, C}, sorted(S & {*NU, *NB, *A, *B, C, *M})
    i = [k for k in (0, 1) if A[k] in S and M[k] in S]
    return "bottom zero unless A.M = nu3 vb2 is put by hand" if i else "bottom exactly zero"


if __name__ == "__main__":
    s, (sets, lost) = Screen(), stored()
    print(len(sets), "sets", dict(Counter(x.split()[0] if x[:6] == "vacuum" else x for x in sets.values())), "lists missing:", lost, flush=True)
    cache, done = Path(sys.argv[2]) if len(sys.argv) > 2 else None, {}
    if cache and cache.exists():
        done = {tuple(r["S"]): r for r in map(json.loads, cache.read_text().splitlines())}
    n, why, named, left, third = Counter(), Counter(), {}, [], Counter()
    with cache.open("a") if cache else open("/dev/null", "w") as g:  # noqa: SIM115
        for k, (S, src) in enumerate(sets.items()):
            r = done.get(S) or {"S": list(S), **s(S)}
            if S not in done:
                g.write(json.dumps(r, default=int) + "\n")
            if k % 2000 == 0:
                print(k, flush=True)
            d = depth(r)
            for a in range(d):
                n[STEPS[a]] += 1
            y = [x for x in r["choices"] if x["top"] and x["bottom"] and not x["QdL"] and not x["udd"]]
            if d == len(STEPS):
                w = reason(S, y[0])
                why[w] += 1
                if w[:4] == "left":
                    left.append({"S": list(S), "content": r["content"], "why": w, "top": y[0]["top"], "bottom": y[0]["bottom"]})
            if r["heavy"] and any((155, 376, 243) in map(tuple, x["top"]) and (155, 379, 283) in map(tuple, x["bottom"]) for x in r["choices"]):
                third["sets with top and bottom of the third multiplet"] += 1
            if src[:4] in ("vacu", "open"):
                named[src] = {"first demand that fails": STEPS[d] if d < len(STEPS) else "none by classes"} | {q: any(x[q] for x in r["choices"]) for q in ("top", "bottom")} | {f"free of {q}": any(not x[q] for x in r["choices"]) for q in ("QdL", "udd", "LLe")}
    out = {"sets left after each demand": {x: n[x] for x in STEPS}, "exact reason of failure of the last ones": dict(why), "third family": dict(third), "named": named, "left": left}
    print(json.dumps({k: v for k, v in out.items() if k != "left"}, indent=1))
    Path(sys.argv[1]).write_text(json.dumps(out, default=int))
