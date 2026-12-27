# ruff: noqa: E501
"""Targeted test of task z3-contents, under a minute, only with files of the repository.

For M13, C20-463D9208 and 895B777C7EE3 (or every stored content with the argument "all", about five minutes) the selection rules are made again and the stored answers are checked with whole numbers:
  certificate  every y has y.q >= 0 on its leaf and y.trace > 0, and the removed fields cover every way to leave no F_j with one product;
  point        fractions p > 0 with sum p q = - trace, no product of a cubic F_j on, no two components joined by a hidden root;
  M13          the short reason: D = 0 needs 58.0, its cubics switch off 13.0 and 86.0, then D = 0 needs 45.0 and 93.0, the only product of F of 27.0;
  895B777C7EE3 the one set with three full matrices, mu from K and one d pair from K has no part that solves the cubic F and keeps them; the light d pair goes to two quarks and not to a quark and a lepton.
Run: python FILE [all]"""

import json
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import allorders_labels as al
import m13_labels as ml
import numpy as np
import z3_contents_exact as ze
import z3_contents_minimal as zm
from generic_count_lib import Model
from generic_count_sets import Count
from m13_nogo import certificate, cubics, feeds
from z3_contents_labels import labels

DATA = Path(__file__).resolve().parents[1] / "data"


def covered(s, fs, bad):
    """Does every part of S with no F_j of one product avoid some field of each set in BAD?  (A leaf kills the parts that are on its good side.)"""
    seen, todo = set(), [frozenset(s)]
    while todo:
        s = todo.pop()
        if s in seen or any(not (s & b) for b in bad):
            continue
        seen.add(s)
        one = [next(t for t in v if set(t) <= s) for v in fs if sum(set(t) <= s for t in v) == 1]
        if not one:
            return False
        todo += [s - {i} for i in set(min(one, key=len))]
    return True


def check(ct, rows):
    q, d = ze.charges(ct)
    big, nm = q.astype(object), [ct.m.c.name[j] for j in ct.neu]
    at, ch, done = {n: i for i, n in enumerate(nm)}, ct.m.d["chars"], set()
    for r in rows:
        ph = ch[ct.m.d["classes"][r["class"]]["first"]]["field"]
        pos = [i for i, j in enumerate(ct.neu) if ph[j] == 0]
        assert len(pos) == r["invariant"]
        if tuple(pos) in done:
            continue
        done.add(tuple(pos))
        if r["answer"] == "D alone":
            y = np.array(r["y"], dtype=object)
            assert all(v >= 0 for v in big[pos] @ y) and d.astype(object) @ y < 0
            continue
        w = cubics(ct, pos)
        assert sorted(sorted(nm[i] for i in t) for t in w) == sorted(map(sorted, r["cubics"]))
        fs = list(feeds(w).values())
        if r["answer"] == "certificate":
            bad = []
            for z in r["tree"]:
                y = np.array(z["y"], dtype=object)
                assert d.astype(object) @ y < 0
                bad.append(frozenset(i for i in pos if big[i] @ y < 0))
            assert covered(pos, fs, bad)
        elif r["answer"] == "point":
            p = {at[n]: Fraction(v) for n, v in r["p"].items()}
            assert min(p.values()) > 0 and set(p) <= set(pos) and all(sum(v * int(q[i][k]) for i, v in p.items()) == int(d[k]) for k in range(q.shape[1]))
            assert not any(set(t) <= set(p) for v in fs for t in v) and not any(set(t) <= set(p) for t in ze.rootpairs(ct, pos))
    return len(done)


def needs(q, d, s, x):
    """D = 0 on the fields S needs X: whole numbers y with y.q >= 0 on the others and y.trace > 0."""
    return certificate(q[[i for i in s if i != x]], d) is not None


def main(every=None):
    data = json.loads((DATA / "z3_contents_exact.json").read_text())
    al.model = ml.model
    for name in data if every else ("C20-D627C772", "C20-463D9208", "895B777C7EE3"):
        with tempfile.TemporaryDirectory() as t:
            f = t + "/m.pkl"
            if name.isdigit():
                labels([name], t)
                f = f"{t}/{name}.pkl"
            else:
                al.main(name.replace("_", ":"), f)
            ct = Count(Model(f, 0))
            print(name, "sets of Z3-neutral fields checked", check(ct, data[name]), flush=True)
            if name == "C20-D627C772":
                q, d = ze.charges(ct)
                at = {ct.m.c.name[j]: i for i, j in enumerate(ct.neu)}
                pos = [i for i, j in enumerate(ct.neu) if ct.m.c.phase[j] == 0]
                fs = feeds(cubics(ct, pos))
                a, b, c, x, y, z = (at[n + ".0"] for n in ("58", "13", "86", "45", "93", "27"))
                assert needs(q, d, pos, a) and fs[b] == {tuple(sorted((a, c)))} and fs[c] == {tuple(sorted((a, b)))}
                left = [i for i in pos if i not in (b, c)]
                assert needs(q, d, left, x) and needs(q, d, left, y) and fs[z] == {tuple(sorted((x, y)))}
            if name == "895B777C7EE3":
                full = [(r, z) for r in json.loads((DATA / "z3_contents_light.json").read_text())["contents"][name]["rows"] for z in r["full"]]
                r, g = full[0]
                ct = Count(Model(f, ct.m.d["classes"][r["classes"][0]]["first"]))
                at = {ct.m.c.name[j]: i for i, j in enumerate(ct.neu)}
                inv = [i for i, j in enumerate(ct.neu) if ct.m.c.phase[j] == 0]
                on = [at[n] for n in g["on"]]
                got = [c for c in zm.choices(ct, on) if min(c["ranks"]) == 3]
                assert ct.cone(on) == on and ct.leftover(on)[0] == 0 and [c["K pairs"] for c in got] == [{"d": 1}]
                g = got[0]["d pair"]
                assert g["phase of xc"] == [0] and g["QQxb"] and g["udxc"] and not (g["uexb"] or g["QLxc"] or g["QxcHd"])
                p = zm.parts(ct, on, list(feeds(cubics(ct, inv)).values()))
                assert p and all(ct.leftover(s)[0] for s in p) and not any(zm.choices(ct, s) for s in p)
    print("z3-contents: all hold")


if __name__ == "__main__":
    main(*sys.argv[1:])
