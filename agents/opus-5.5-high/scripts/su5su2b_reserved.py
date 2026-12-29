"""Reserved observables at the points of su5su2b_point.py: quark and lepton masses and mixings.

Couplings 10 10 5 and 10 5b 5b with up to three vevs, projected on the light families and on the
light Higgs pair.  Holomorphic numbers at the string scale: no field normalisation, no running.
Run: python su5su2b_reserved.py POINTS.json OUT.json
"""

import json
import sys

import numpy as np
import su5su2b_model as sm
from su5su2_vacuum import Y5, Y10

TOP = 3


def null(m, n):
    """Basis (rows) of the n lightest columns, and the next mass."""
    s, v = np.linalg.svd(m)[1:]
    s = np.r_[s, np.zeros(len(v) - len(s))]
    return v[len(v) - n :], np.sort(s)[: n + 1]


def look(row):
    m = sm.Model(row["seed"], 5)
    x = np.array([row["vevs"][m.comp[n]] for n in m.on])
    y = sm.Model(row["seed"], TOP)
    out = {}
    tens = [t for t in m.components("TQ") if t[0] == "T" or t[-1] == "u"]
    rows = m.components("tq")
    fam = {p: null(m.matrix(rows, tens, x, Y10[p]), 3)[0] for p in Y10}
    big, bar = m.components("PD"), m.components("pd")
    q5 = [r for r in big if (r[0] == "P" and r[1] in "456789") or (r[0] == "D" and r[-1] == "d")]
    p5 = [r for r in big if r not in q5]
    b5 = [c for c in bar if (c[0] == "d" and c[-1] == "u") or c in ("p2", "p3", "p4")]
    f5 = [c for c in bar if c not in b5]
    dq = null(m.matrix(p5, f5, x, Y5["colour"]), 3)[0]
    lep = null(m.matrix(p5, f5, x, Y5["weak"]), 3)[0]
    block = m.matrix(q5, b5, x, Y5["weak"])
    hd, hu = null(block, 1)[0][0], null(block.T, 1)[0][0]
    yh = Y5["weak"]

    def coupling(first, second, higgs, names, legs, odd):
        t = np.zeros((len(names[0]), len(names[1])))
        for k, h in enumerate(names[2]):
            if abs(higgs[k]) < 1e-9:
                continue
            for i, a in enumerate(names[0]):
                for j, b in enumerate(names[1]):
                    t[i, j] += higgs[k] * y.value((a, b, h), x, legs, odd=odd)
        return first @ t @ second.T

    up = coupling(fam["Q"], fam["u"], hu, (tens, tens, q5), (Y10["Q"], Y10["u"], yh), False)
    down = coupling(fam["Q"], dq, hd, (tens, f5, b5), (Y10["Q"], -Y5["colour"], -yh), True)
    lept = coupling(fam["e"], lep, hd, (tens, f5, b5), (Y10["e"], -yh, -yh), True)
    uu, su, _ = np.linalg.svd(up)
    ud, sd, _ = np.linalg.svd(down)
    out["up"], out["down"] = su.tolist(), sd.tolist()
    out["lepton"] = np.linalg.svd(lept)[1].tolist()
    out["CKM"] = abs(uu.T @ ud).tolist()
    out["Hu"] = {n: round(float(z), 3) for n, z in zip(q5, hu, strict=True) if abs(z) > 0.05}
    out["Hd"] = {n: round(float(z), 3) for n, z in zip(b5, hd, strict=True) if abs(z) > 0.05}
    return out


def main(path, dest):
    rows = [r for r in json.load(open(path)) if r["doublets"][0] < 1e-9 < 1e-6 < r["doublets"][1]]
    out = []
    for r in rows:
        z = look(r)
        out.append({"seed": r["seed"], "A1-": r["vevs"]["A1-"]} | z)
        print("seed", r["seed"], round(r["vevs"]["A1-"], 3), "Hu", z["Hu"], "Hd", z["Hd"])
        for k in ("up", "down", "lepton"):
            print("  ", k, " ".join(f"{v:.2e}" for v in z[k]))
        print("   CKM", np.round(z["CKM"], 3).tolist(), flush=True)
    with open(dest, "w") as f:
        json.dump(out, f, indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
