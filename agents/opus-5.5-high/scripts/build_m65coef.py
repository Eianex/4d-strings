# ruff: noqa: E501, E731, E741, N806
r"""build-m65coef: the three-field couplings of M65 as the string gives them (report build-m65coef.md)

uses  : which three-field couplings the stored vacua of build-m65two use, by class
signs : the momentum of every field, the test that all of them live in one lattice, every coupling with its sign, gauge identities
fterms: F equations with three fields: how many products each has, which signs and phases a change of names removes
write : the table for build-m65three (data/build_m65coef.json)
Needs the programs of branch build-planefam (build_m65two and those it imports) in PYTHONPATH.
"""
import collections
import itertools
import json
import sys
from pathlib import Path

import build_m65two as M
import numpy as np

B, G, C = M.B, M.G, collections.Counter
HERE = Path(__file__).resolve().parent
STORE = HERE.parent / "data" / "build_m65coef.json"
VAC = ("18", "33")


def kind(v, a):
    n = v.f.nm[v.m.fa[a]]
    return "U" if n == "U" else "t" if n == "t" else "w"                      # w: any sector turned by the second operation (w, wt, wtt)


def cubics(v, L=None):
    """all three-field products allowed by charges, planes and copies; L: only these fields"""
    L = list(range(v.n)) if L is None else list(L)
    by, out = collections.defaultdict(list), set()
    for a in L:
        by[int(v.h[a])].append(a)
    for a, b in itertools.combinations_with_replacement(L, 2):
        for c in by.get(int(-v.h[a] - v.h[b]), ()):
            if c >= b and v.m.right((a, b, c)):
                out.add((a, b, c))
    return sorted(out)


def uses():
    P = json.loads(M.STORE.read_text())
    print("stored vacua by set:", dict(C(k.split()[0] for k in P)))
    for n in sorted({k.split()[0] for k in P}, key=int):
        v, E = M.ready(n)
        s = set(E)
        T = cubics(v)
        ev = set(v.even)
        W = [t for t in T if set(t) <= ev]
        F = [t for t in W if len(s & set(t)) >= 2]
        on = [t for t in T if s & set(t)]
        vis = [t for t in on if sum(x in s for x in t) == 1 and not set(t) <= ev]
        print("set", n, "fields on", len(E), "| all three-field products of the string", len(T), "| neutral even", len(W), "of them with two or three on (enter F)", len(F), dict(C("".join(sorted(kind(v, a) for a in t)) for t in F)))
        print("     masses with one value", len(vis), dict(C("".join(sorted(kind(v, a) for a in t)) for t in vis)), "| top", [v.lab(a) for a in v.t], "same field twice", sum(len(set(t)) < 3 for t in T), flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
