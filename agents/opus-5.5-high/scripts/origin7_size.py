# ruff: noqa: E501, E731, E741
r"""T3: does a hidden condensate push the growing plane to grow or to shrink? (task origin-7, question 4; sign and order of magnitude only)

In a D = 6 limit let S_a = (sum over hypermultiplets - sum over vectors) of (a.p)^2 / a^2 for a root a of the group: S_a = 2 sum T - 2 h, the N = 2 beta coefficient.
The factorised anomaly fixes the one-loop gauge function for a large plane, 1/alpha_a = S2 + (S_a - 12) T2 / 12 (E8 with n = -12: S_a = -60, slope -6 = n / 2).
Superpotential of a pure group SU(N): |W| ~ M^3 exp(-2 pi / (N alpha_a)).  Slope of log |W| with T2: -(2 pi / N) (S_a - 12) / 12.  Positive: energy grows with the plane.
Also: massless matter of the hidden groups in D = 4 at the symmetric point (chiral index sum T) and its beta coefficient b = 3 N - sum T.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import json
from collections import Counter

import networkx as nx
import numpy as np
from origin6_lattice import DATA
from origin6_limit import ade, t3


def hidden(m):
    """{name: roots} of the gauge factors left by the growing direction, neutral under the Standard Model."""
    r = m.roots[:, :22]
    r = r[(np.abs(r @ m.P.T).max(1) < 1e-6) & (np.abs(r @ m.sm.T).max(1) < 1e-6)]
    g = nx.Graph()
    g.add_nodes_from(range(len(r)))
    g.add_edges_from(zip(*np.nonzero(np.abs(r @ r.T) > 0.5), strict=True))
    return {ade(r[list(c)]): r[list(c)] for c in nx.connected_components(g)}


def matter(m, roots):
    """Sum of T over the chiral fields of T3 at the symmetric point: sum (a.p)^2 = 2 T a^2 / 2 for one root a."""
    a = roots[0]
    p = np.array([v[:22] for v in m.fields if v @ m.J > 0])
    return float(((p @ a) ** 2).sum() / (2 * (a @ a) / 2) / 2)


def study():
    m = t3()
    h = hidden(m)
    N = {"A4": 5, "A2": 3}
    print("hidden groups", {k: len(v) for k, v in h.items()})
    for k, r in h.items():
        t = matter(m, r)
        print(k, "sum T of all chiral fields at the symmetric point", t, "b = 3N - sum T =", 3 * N[k] - t)
    out = Counter()
    for row in json.loads((DATA / "origin6_limits.json").read_text()):
        d = m.limit(np.array(row["plane"]))
        q, v = (d["hyper"] @ d["q"])[:, :22], (d["gauge"] @ d["q"])[:, :22]
        s = {k: round(float((((q @ r[0]) ** 2).sum() / 4 - ((v @ r[0]) ** 2).sum()) / (r[0] @ r[0])), 3) for k, r in h.items()}
        out[row["group"], tuple(row["S/a^2"]), tuple(sorted(s.items()))] += 1
        print(row["group"], "SM", row["S/a^2"], "hidden", s, "slope of log|W| per unit of T2", {k: round(-(2 * np.pi / N[k]) * (x - 12) / 12, 2) for k, x in s.items()}, flush=True)
    return out


if __name__ == "__main__":
    study()
