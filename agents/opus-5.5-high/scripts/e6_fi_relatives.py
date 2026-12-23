"""Anomalous U(1) of the three-family models of e6_parent_first.py (all embeddings and pairs).

A model is a pair (h1, h2) of supersymmetric models: one end of the segment keeps the fields of
h1, the other the conjugates of those of h2, so T = Tr q = (T(h1) - T(h2))/2 and T_0 = T(h1)/2,
T_1 = -T(h2)/2. For each kind (net content of theta and theta^3): T^2, T_0.T, T_1.T, the values of
q.T of the charged fields of each kind, and whether neutral fields can cancel the term exactly
(D-flat, sum w q = -T), all together or one of them alone.
    python e6_fi_relatives.py DIR            (uses DIR/susy_states.pkl and DIR/scan.pkl)
"""

import json
import pickle
import sys
from collections import Counter, defaultdict
from pathlib import Path

import e6_fi_sign as fs
import e6_parent_first as pf
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_fi_relatives.json"


def fields(st, sign, odd=True):
    q = [sign * np.array(z) for (a, z), n in st.items() for _ in range(n) if (a in (1, 3)) == odd]
    return np.array(q).reshape(-1, 14) / 6


def kinds(q, e):
    """Name of each weight: colour singlets, tripletes, doublets by hypercharge."""
    f, a, b, k = (np.array(x) for x in e)
    la, lb, lw = q @ a, q @ b, q @ k
    y = np.round(6 * (q @ f) - 6 * (la + 2 * lb) / 3 - 3 * lw).astype(int)
    col = np.round(np.abs(la) + np.abs(lb)).astype(int)
    return [("C" if c else "") + ("2" if w else "1") + f"({z})" for c, w, z in
            zip(col, np.round(np.abs(lw)).astype(int), y, strict=True)]


def main():
    starts = pf.Starts(sys.argv[1])
    spec = fs.spectra(starts)
    f = starts.folder / "scan.pkl"
    found = pickle.loads(f.read_bytes()) if f.exists() else {}
    rows = defaultdict(list)
    for key in pf.PARENTS:
        par, st = starts.parent(*key), spec[key]
        if key not in found:
            found[key] = pf.scan(par)
            f.write_bytes(pickle.dumps(found))
        emb, gi = found[key][2], np.linalg.inv(par.g)
        traces = [fs.trace(s) for _, s in st]
        for i, j, k, c in found[key][0]:
            t0, t1 = traces[j] / 2, -traces[k] / 2
            t, e = t0 + t1, emb[i]
            q = np.concatenate([fields(st[j][1], 1), fields(st[k][1], -1)])
            name, qt = np.array(kinds(q, e)), np.round(q @ gi @ t, 3)
            neutral = fs.is_neutral(q, e)
            flat = tuple(bool(fs.flat(q[neutral], s * t)) for s in (-1, 1))
            r = -(q @ gi @ t) / float(t @ gi @ t)       # one field alone: q = -r T with r > 0
            one = neutral & (r > 1e-6) & (np.abs(q + r[:, None] * t).max(1) < 1e-6)
            flat += (bool(one.any()),)
            low = {str(n): float(qt[name == n].min()) + 0. for n in sorted(set(name))
                   if n != "1(0)"}
            rows[key, c].append((round(float(t @ gi @ t), 3), round(float(t0 @ gi @ t), 3),
                                 round(float(t1 @ gi @ t), 3), flat, tuple(low.items()),
                                 (i, j, k)))
    table = []
    for (key, c), r in rows.items():
        print("parent", key, pf.show(dict(c)))
        for x, n in Counter(x[:5] for x in r).most_common():
            t2, a, b, flat, low = x
            table.append({"parent": key, "content": pf.show(dict(c)), "pairs": n, "T2": t2,
                          "ends": [a, b], "flat": flat, "lowest": dict(low),
                          "example": next(y[5] for y in r if y[:5] == x)})
            print("  ", n, "T^2", t2, "ends", (a, b), "D-flat (right, wrong sign, one alone)", flat,
                  "worst", min(v for _, v in low),
                  {k: v for k, v in low if v < 0}, table[-1]["example"])
    print("one neutral field cancels the term alone:", sum(x["pairs"] for x in table
                                                           if x["flat"][2]))
    print("pairs with T = 0:", sum(x["pairs"] for x in table if not x["T2"]), "of",
          sum(x["pairs"] for x in table))
    DATA.write_text(json.dumps(table, separators=(",", ":")).replace('},{', '},\n{') + "\n")

if __name__ == "__main__":
    main()
