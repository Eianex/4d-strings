"""Complete list of the symmetries left by vevs that keep the proton, for one string.

Writes the charges for su5su2b_flats.cpp, runs it, and keeps the flats that D = 0 (T3, X, A, B)
can really generate.  Run: python su5su2b_filter.py SHIFT T1,T2 PROGRAM OUT.json
"""

import json
import subprocess
import sys

import su5su2b_classes as cl


def main(shift, torsion, program, path):
    s = cl.String(shift, torsion)
    text = [str(len(s.gens)), *(" ".join(map(str, r)) for r in s.g.tolist())]
    text += [str(len(s.names))]
    text += [f"{s.kind[x]} " + " ".join(map(str, s.row[x].tolist())) for x in s.names]
    r = subprocess.run([program], input="\n".join(text), capture_output=True, text=True, check=True)
    print(shift, torsion, r.stderr.strip(), flush=True)
    rows, flat = [], {}
    for line in r.stdout.splitlines():
        f, *_ = map(int, line.split())
        d = s.dflat(f)
        if d in flat:
            continue
        b = cl.START
        for i in range(len(s.gens)):
            if d >> i & 1:
                b = cl.insert(b, s.g[i])
        x = flat[d] = s.look(b)
        ok = not (x["extra10"] or x["extra5"] or x["udd"]) and x["bottom"]
        if ok and any(s.kind[g] == "A" for i, g in enumerate(s.gens) if d >> i & 1):
            on = [g for i, g in enumerate(s.gens) if d >> i & 1]
            rank = sum(1 for q in b if not any(q[:11]))
            row = {"on": on, "rank": rank, "octets": x["octets"]}
            row |= {"ten": sorted(x["ten"].values()), "five": sorted(x["five"].values())}
            rows.append(row)
    print("  with D = 0 and a 24:", len(rows), flush=True)
    count = {}
    for r in rows:
        k = r["rank"], r["octets"], tuple(r["ten"]), tuple(r["five"])
        count[k] = count.get(k, 0) + 1
    for k, n in sorted(count.items()):
        print("   (charges broken, octets with mass, light 10, light 5b)", k, n)
    with open(path, "w") as f:
        json.dump(rows, f, indent=0)


if __name__ == "__main__":
    a = sys.argv
    main(int(a[1]), tuple(map(int, a[2].split(","))), a[3], a[4])
