"""Verdict on R6443 from the output of skeptic_kp.exe (task skeptic).

Row key: outside SU(5), no net exotics, N, k, k_P (first non-zero net number made positive); then
readings (one per Weyl orbit of (a, b, w, F)) and models. Also the comparison of the family counts
with data/e6_z6i_class.json, and where the two old samples (every 8th, starts 0 and 3) were thin.
Run: python FILE full.json [full.txt]
"""
import json
import re
import sys
from collections import Counter
from pathlib import Path

rows = json.load(open(sys.argv[1]))
c, z, odd, bad, inside, exo, ko = Counter(), Counter(), Counter(), [], Counter(), Counter(), 0
for t in rows:
    for key, n, _, h in t["rows"]:
        k = key.split(",")
        out, only = int(k[0]), int(k[1])
        if not only:
            exo[out, "k_P even" if k[3] == "0" else "k_P odd", "Q + d mod 4 =", int(k[2])] += n
            continue
        N, kk, kp = map(int, k[2:])
        ko += n * (kk % 2)
        ok = (2 * N + kk) % 4 == 0
        if not out:
            inside[kp % 2, ok] += n
            continue
        c["readings"] += n
        c["k_P odd" if kp % 2 else "k_P even", "N = k/2 mod 2" if ok else "N != k/2 mod 2"] += n
        if kp % 2 == 0 and not ok:
            bad.append((t["type"], key, n, h))
        if kk == 0:
            z["k_P odd" if kp % 2 else "k_P even", N] += n
        elif kp % 2:
            odd[N, kk, kp] += n
print("lattices", len(rows), "classes", sum(t["classes"] for t in rows), "run",
      sum(t["run"] for t in rows), "with a frame outside SU(5)", sum(t["outside"] for t in rows),
      "| worst Green-Schwarz defect", max(t["GS"] for t in rows))
print("no exotics, outside SU(5):", dict(c))
print("EXCEPTIONS", bad)
print("k = 0 by N:", dict(sorted(z.items())))
print("k_P odd, k != 0 (N, k, k_P):", dict(odd.most_common(12)))
print("inside SU(5), (k_P mod 2, rule holds):", dict(inside), "| k odd anywhere:", ko)
print("with net exotics:", dict(sorted(exo.items())))
if len(sys.argv) > 2:
    d = json.loads((Path(__file__).parents[1] / "data/e6_z6i_class.json").read_text())
    old = {t["type"]: t for t in d["invariant lattices"]}
    same = 0
    for line in open(sys.argv[2]):
        m = re.match(r"type (\d+):.*outside SU\(5\) (\d+),.*families out (.*) in (.*), \d+ s", line)
        if m:
            x = old[int(m[1])]
            new = [dict(a.split(":") for a in s.split()) for s in (m[3], m[4])]
            ref = [{a: str(b) for a, b in x[w].items()} for w in (
                "equal numbers of Q,u,d,L,e outside SU(5)", "inside SU(5)")]
            same += new == ref and int(m[2]) == x["frames outside SU(5): models"]
    print("lattices with the same family counts as z6i-class:", same)
