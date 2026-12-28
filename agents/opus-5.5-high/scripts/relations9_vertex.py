# ruff: noqa: E501
r"""Runs relations9_vertex.cpp on the stored characters with the Higgs protected (task relations-9): pointed vacua with independent charges, where J is a number.

Run: python FILE CACHE SETS BINARY OUT.jsonl SECONDS MOST [KEY,..]        MOST: characters per content and light pattern (largest number of class-0 fields first), 0 = all
"""

import json
import subprocess
import sys
from collections import Counter

from relations9_lib import Case, Content, W, contents


def text(q):
    n, r = q.C.shape
    many = Counter(tuple((-q.f[X]).tolist()) for X in q.tee)
    out = [None, *(" ".join(map(str, v)) for v in q.C.tolist()), " ".join(map(str, (-q.T).tolist()))]
    out += [f"{m} " + " ".join(map(str, v)) for v, m in many.items()]
    pairs = [(b, i, j, (-q.f[x] - q.f[y]).tolist()) for b, (_, _, A, B, _) in enumerate(q.blocks) for i, x in enumerate(A) for j, y in enumerate(B)]
    out += [f"{b} {i} {j} " + " ".join(map(str, h)) for b, i, j, h in pairs]
    out += [f"{b[4]} {W.get(b[0], 0)}" for b in q.blocks]
    out[0] = f"{r} {n} {len(many)} {len(pairs)} {len(q.blocks)}"
    return "\n".join(out) + "\n"


def run(q, binary, seconds, seed=1):
    return json.loads(subprocess.run([binary, str(seconds), str(seed)], input=text(q), capture_output=True, text=True, check=True).stdout)


def pick(zs, most):
    best = {}
    for z in sorted(zs, key=lambda z: -z["n0"]):
        best.setdefault(json.dumps(z["p"], sort_keys=True), []).append(z)
    return [z for v in best.values() for z in (v[:most] if most else v)]


def main(cache, sets, binary, out, seconds, most, keys=""):
    cs, S = contents(cache), json.load(open(sets))
    with open(out, "a") as f:
        for key in keys.split(",") if keys else S:
            c = Content(cs[key])
            for z in pick(S[key], int(most)):
                q = Case(c, z["x"])
                o = {"key": key, "x": z["x"], "light": z["p"], "D": z["D"], "U(1)s": len(c.free), "n0, nt": [len(q.zero), len(q.tee)], "hidden steps": len(cs[key]["hidden"])} | run(q, binary, seconds)
                f.write(json.dumps(o) + "\n")
                f.flush()
                a = {k: [(b["u"], b["v"], b["w"]) for b in v] for k, v in o.items() if isinstance(v, list) and v and isinstance(v[0], dict)}
                print(key, z["p"], len(c.free), o["n0, nt"], "steps", o.get("steps"), "hits", o.get("hits"), "pairs", o.get("heavy pairs"), a, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
