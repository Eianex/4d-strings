# ruff: noqa: E501, E701, E702, E741
"""build-rule3, on the strings: is the anomaly of the order-three rule the same for every force?

anomaly PLACE   (M in the environment, as in build_six2.py): 2 A of every exact rule, force by force
Needs build_light25.py, build_six2.py and their helpers of branch opus-5.5-high/build-m72vac in PYTHONPATH (C74, PURE as there).
2 A = sum of index (1 for a triplet or doublet) x (number of the scalar - W / 2) + C x W.
"""
import sys

import build_light25 as Y
import numpy as np


def anomaly(place):
    s = Y.Z.string(place); V, mod, w, roots = Y.every(s)
    G = [("colour", s.x["sm"][0], 3), ("weak", s.x["sm"][2], 2), ("SO(8)", s.root[0], 6), ("SU(8)", s.eight[0], 8)]
    for b in Y.L.blocks(s.x["g"]):                                  # other hidden forces
        if Y.L.name(b)[0] not in ("SO(8)", "SU(8)") and not (abs(b @ s.x["sm"].T) > 1e-6).any(): G.append((Y.L.name(b)[0] + " hidden", b[0], Y.L.name(b)[1]))
    n = [(s.X @ v)**2 / 2 for _, v, _ in G]
    print("string", Y.Z.M0, place, "| index of the matter", {g[0]: round(float(q.sum()), 2) for g, q in zip(G, n, strict=True)})
    T = np.array([q @ s.X for q in n]); print("  control, every U(1): largest difference between forces", round(float(abs(T - T[0]).max()), 6))
    for nm, x, W, M in (("height in D4", V[:, -2], 24, 36), ("height in A2", V[:, -1], 6, 18)):
        z = [round(float(q @ (x - W / 2)) + g[2] * W) for q, g in zip(n, G, strict=True)]
        print(f"  {nm}: W {W} modulo {M}, 2 A modulo {M}:", {g[0]: v % M for g, v in zip(G, z, strict=True)}, "| colour minus weak in units of W, modulo 3:", round((z[0] - z[1]) / W % 3, 3))


if __name__ == "__main__": {"anomaly": anomaly}[sys.argv[1]](*sys.argv[2:])
