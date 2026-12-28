# ruff: noqa: E501, E741
r"""D = 4, half turn of the three right planes: strings without neutral scalars, by Niemeier lattice, with every one-loop mass  (task origin-22).

Structure: v acts on every simple factor of the parent by a cominuscule node or not at all, so that no left current has phase -1 and there is no untwisted scalar.
Fixed seed, TRIES choices of nodes for each frame of D2; it is a sample of a finite set, not a complete list.
Run: python FILE scan TRIES OUT.json NAME ... | python FILE show OUT.json (strings with every mass positive) | python FILE best OUT.json
"""
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from origin21_quarter import niemeier
from origin22_half import TOL, Left, anomaly, factors, frames, half4, net, shifts, summary
from origin22_mass import scalars, vacuum


def roots(s):
    return np.unique(np.round(np.array([w for a, w in s["vec"] if a == (0,)]), 6), axis=0)


def scan(names, tries, path):
    out, count = [], []
    for name in names:
        for L in frames(name, 2).values():
            seen, c = set(), Counter()
            for v, _ in shifts(L, tries=tries):
                if abs(2 * v @ v - round(2 * v @ v)) > TOL:
                    continue
                c["matched"] += 1
                M = half4(L, v)
                if any(x[5] < -TOL for x in M.sector((2,))):
                    c["tachyon"] += 1
                    continue
                s = summary(M)
                assert not s["tachyons"]
                F, n, R = s["fermions"], net(s["fermions"]), roots(s)
                g = "+".join(x for x, _ in factors(R))
                mult = sorted(Counter(n.values()).items())
                k = g, len(F), len(s["scalars"]), sum(n.values()), str(mult), tuple(s["neutral"])
                if k in seen:
                    continue
                seen.add(k)
                rows = [(x[0], x[1], round(float(x[2]), 2)) for x in scalars(M)] if s["neutral"] == [0, 0] else []
                bf = 4 + 2 * (22 + len(R)) + len(s["scalars"]) - 2 * len(F)
                out.append({"lattice": name, "roots": len(L.roots), "v": v.round(9).tolist(), "frame": L.f.tolist(), "group": g, "weyl": len(F), "scalars": len(s["scalars"]),
                            "net": sum(n.values()), "copies": mult, "neutral": s["neutral"], "Nb-Nf": bf, "masses": rows, "anomaly": round(anomaly(F)[0], 8)})
            c["spectra"] = len(seen)
            count.append((name, len(L.roots), dict(c)))
            print(*count[-1], flush=True)
        Path(path).write_text(json.dumps({"count": count, "strings": out}))


def load(r):
    B, _, _ = niemeier(r["lattice"])
    return half4(Left(B, np.array(r["frame"])), np.array(r["v"]))


def content(M):
    """[(factor, {(Dynkin labels, sector): number of left-handed copies})]."""
    s = summary(M)
    q, sec = np.array([w for _, w in s["fermions"]]), [a[0] for a, _ in s["fermions"]]
    out = []
    for n, S in factors(roots(s)):
        d = np.round(q @ S.T).astype(int)
        c = Counter((tuple(int(y) for y in x), a) for x, a in zip(d, sec, strict=True) if (x >= 0).all() and x.any())
        out.append((n, dict(c)))
    return out


if __name__ == "__main__":
    if sys.argv[1] == "scan":
        scan(sys.argv[4:], int(sys.argv[2]), sys.argv[3])
    else:
        D = json.loads(Path(sys.argv[2]).read_text())["strings"]
        ch = [r for r in D if r["net"]]
        print("spectra", len(D), "| chiral", len(ch), "| copies divisible by 4:", sum(all(a % 4 == 0 for a, _ in r["copies"]) for r in ch), "| largest anomaly", max(r["anomaly"] for r in D),
              "| all masses positive", sum(min(x[2] for x in r["masses"]) > .5 for r in ch if r["masses"]), "| no massless scalar", sum(r["scalars"] == 0 for r in ch))
        for r in ch:
            if r["masses"] and min(x[2] for x in r["masses"]) > .5:
                M = load(r)
                V, n, cov = vacuum(M)
                print(r["lattice"], r["roots"], r["group"], "weyl", r["weyl"], "scalars", r["scalars"], "Nb-Nf", r["Nb-Nf"], round(float(n), 1), "V", round(float(V), 4), sorted({tuple(x) for x in r["masses"]}), flush=True)
                if sys.argv[1] == "best":
                    for x in content(M):
                        print("    ", *x)
