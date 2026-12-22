"""Orbits 0 and 1 have the same massless charge table, up to a rotation of the u(1)^8 (R6024).

Vertices: highest weights with nonzero u(1) charge, coloured by Dynkin labels up to a permutation
and conjugation of the three su(3), multiplicity and charge norm. Edges carry the scalar product
of the charges and whether the two fields have the same Dynkin labels. A graph isomorphism is an
isometry between the two sets of charges. All sectors are taken together.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_orbit_same_charges.py
"""

import itertools
import json
from fractions import Fraction as Fr

import e6_orbit_embeddings as em
import networkx as nx
import sympy as sp


def graph(table):
    inv = sp.Matrix([[sp.Rational(x) for x in r] for r in table["u1_gram"]]).inv()
    g = [[Fr(int(x.p), int(x.q)) for x in inv.row(i)] for i in range(inv.rows)]

    def ip(x, y):
        return sum(a * g[i][j] * b for i, a in enumerate(x) if a for j, b in enumerate(y) if b)

    out, top = nx.Graph(), []
    for d, u, n in table["states"]:
        u = tuple(map(Fr, u))
        if min(d) >= 0 and any(u):
            top.append((tuple(d), u))
            out.add_node(top[-1], label=(sum(d), n, ip(u, u)))
    for x, y in itertools.combinations(top, 2):
        out.add_edge(x, y, label=(ip(x[1], y[1]), x[0] == y[0]))
    return out


def same(a, b):
    def match(x, y):
        return x["label"] == y["label"]
    return nx.is_isomorphic(graph(a), graph(b), node_match=match, edge_match=match)


if __name__ == "__main__":
    data = json.loads(em.DATA.read_text())
    a, b = (data[f"orbit {i}, first shift"] for i in (0, 1))
    print("charged highest weights", len(graph(a)), len(graph(b)), "isometric:", same(a, b))
