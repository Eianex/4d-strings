# ruff: noqa: E501, I001
"""Which particles of M30 and M43 are made with the 1/6 excitation (task core-mode, R10706-R10708).

Reads only stored strings and the two engines m30_engine / m33_engine.  Sector k of the turn: k = 1 is the sector whose
massless scalar is the 1/6 excitation; k = 0 uses the 1/2 excitation; k = 2 and 3 have a massless vacuum.
Run: python core_mode_matter.py M30|M43
"""
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
SM = {("3", 2, 1): "Q", ("3b", 2, -1): "Q~", ("3b", 1, -4): "u", ("3", 1, 4): "u~", ("3b", 1, 2): "d", ("3", 1, -2): "d~",
      ("1", 2, -3): "L or Hd", ("1", 2, 3): "Hu", ("1", 1, 6): "e", ("1", 1, -6): "e~", ("1", 1, 0): "neutral"}


def load(name):
    if name == "M43":
        import guarded_build_engine                                      # noqa: F401  (registers the string)
        import m33_engine
        return m33_engine.New("G4")
    from m30_values import Values
    from nosusy_e6_engine import Left, comp
    row = json.loads((DATA / "sixth_susy.json").read_text())["strings"][0]
    assert row["V"] == [0, 23, 37, 3, 15]
    y, L, k = np.array(row["Y"]), Left("E6E6E6A2A2"), 0
    if len(y) != L.off[-1] or abs(2 * y @ y - row["kY"]) > 1e-6:          # stored on simple roots
        y = np.concatenate([y[(k := k + len(comp(t)[1])) - len(comp(t)[1]):k] @ comp(t)[1] for t in L.types])
    assert abs(2 * y @ y - row["kY"]) < 1e-6
    return Values(y=y)


if __name__ == "__main__":
    name = sys.argv[1]
    s = load(name)
    dim = {"1": 1, "3": 3, "3b": 3}
    n = Counter()
    for kind, k in zip(s.kind, s.k, strict=True):
        n[SM.get(kind, "other"), int(k)] += 1 / dim[kind[0]] / kind[1]
    print(name, "chiral superfields (components)", len(s.P), "by sector", dict(sorted(Counter(map(int, s.k)).items())))
    print(f"{'':9}" + "".join(f"  T{k:<4}" for k in range(4)) + "  all")
    for w in list(SM.values()) + ["other"]:
        v = [round(n[w, k], 3) for k in range(4)]
        print(f"{w:9}" + "".join(f"  {x:<5g}" for x in v) + f"  {sum(v):g}")
    print("net:")
    for a, b in (("Q", "Q~"), ("u", "u~"), ("d", "d~"), ("e", "e~"), ("L or Hd", "Hu")):
        v = [round(n[a, k] - n[b, k], 3) for k in range(4)]
        print(f"{a:9}" + "".join(f"  {x:<5g}" for x in v) + f"  {sum(v):g}")
    h = {k: sorted({tuple(np.round(6 * x).astype(int).tolist()) for x in s.H[s.k == k]}) for k in range(4)}
    print("6 x H of the scalars by sector", h)
    print("left P^2 = 2 for all:", bool(np.allclose((s.P ** 2).sum(1), 2)), "| fields of T1 with zero gauge charge:", int((np.abs(s.P[s.k == 1]).max(1) < 1e-6).sum()))
    roots = s.gauge
    single = (np.abs(s.P @ roots.T) < 1e-6).all(1)
    print("T1 fields neutral under every non-abelian factor", int((single & (s.k == 1)).sum()), "of", int((s.k == 1).sum()))
    print("cubic terms by sectors", dict(sorted(Counter(tuple(sorted(int(s.k[i]) for i in t)) for t in s.triples).items())))
    # SU(3)^3 anomaly of colour sector by sector, everything with colour included
    cube = Counter()
    a = s.colour[0]
    b = next(r for r in s.colour if abs(r @ a + 1) < 1e-6)
    lam = (a - b)                                                        # a direction whose cube is not zero on 3
    for p, k in zip(s.P, s.k, strict=True):
        cube[int(k)] += (p @ lam) ** 3
    unit = 1.0
    ref = [p for p, kd in zip(s.P, s.kind, strict=True) if kd[0] == "3"]
    if ref:
        i = next(j for j, kd in enumerate(s.kind) if kd[0] == "3")
        orb = [r for r in range(len(s.P)) if s.kind[r] == s.kind[i] and s.k[r] == s.k[i]]
        unit = sum((s.P[j] @ lam) ** 3 for j in orb) / (len(orb) / 3)
    print("SU(3)^3 of colour by sector, in triplets", {k: round(v / unit, 3) for k, v in sorted(cube.items())}, "sum", round(sum(cube.values()) / unit, 6))
