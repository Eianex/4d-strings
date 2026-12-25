# ruff: noqa: E501
r"""Half turn of one right plane in E16B8B00F3E2 or content 10, derived on the covariant lattice (task z4r-e16b).

Uses Lift, flips and labels of a2cubed_28_z4r_{symmetry,labels}.py; no phase formula of plane_exchange_action.py enters the derivation. That
file is read only at the end, to compare: eta(theirs) - eta(mine) must be a character of the label group (every integer relation between
the labels of the fields and W gives 0), with one free sign for each exchanged pair.
Run: python FILE wide:41:0:1|78:10:ORDER:TORSION OUT.pkl
"""

import itertools
import pickle
import sys
from collections import Counter
from fractions import Fraction as Fr

import a2cubed_couplings as co
import a2cubed_lattices as al
import a2cubed_rules as ru
import numpy as np
import plane_exchange_all as pa
from a2cubed_28_z4r_labels import labels, smith
from a2cubed_28_z4r_symmetry import Lift, flips, setup

PATH = {"wide": "data/a2cubed_wide.json", "78": "data/a2cubed_definitions.json"}


def export(fl):
    m = fl.m
    return {"f": [(f.n, np.array(f.charge), np.array(f.odd), f.pr, f.ro, f.r, f.lab) for f in fl.f], "gram": fl.lat.gram, "nu": fl.lat.nu,
            "gr": m.gr, "sig": m.sig, "s": fl.s, "vec": [(pl, pr) for g, pl, pr, r, lv, w in ru.states(m, 1.0) if lv == 0], "d": m.d}


def relations(lab):
    """Integer relations between the rows (labels of the fields, then W): basis of the left kernel."""
    d, v, _ = smith(lab.T)
    return v[:, len(d):].T


def compare(mine, theirs, lab, mod, pairs):
    """(relations, violations left with the best signs): signs s_p in Z/2, solved by elimination over GF(2)."""
    k, n = lab.shape
    ext = np.zeros((k, n + len(mod)), dtype=object)
    ext[:] = 0
    ext[:, :n] = lab
    rel = []
    full = np.vstack([ext[:, :n], np.array([[m if j == n - len(mod) + i else 0 for j in range(n)] for i, m in enumerate(mod)], dtype=object).reshape(len(mod), n)])
    for r in relations(full):
        rel.append(r[:k])
    diff = [(a - b) % 1 for a, b in zip(theirs, mine, strict=True)]
    rows = []
    odd = 0
    for r in rel:
        x = sum((int(c) * d for c, d in zip(r, diff, strict=True) if c), Fr(0)) % 1
        s = [int(r[i] + r[j]) % 2 for i, j in pairs]
        if x not in (0, Fr(1, 2)):
            odd += 1
            continue
        rows.append([*s, int(2 * x)])
    m = np.array(rows, dtype=np.int64) % 2
    r = 0
    for c in range(m.shape[1] - 1):
        p = [i for i in range(r, len(m)) if m[i, c]]
        if p:
            m[[r, p[0]]] = m[[p[0], r]]
            for i in range(len(m)):
                if i != r and m[i, c]:
                    m[i] ^= m[r]
            r += 1
    return len(rel), odd, int(m[r:, -1].sum()), r


def aligned(eta, fl, rows, swapped):
    """The lift may contain a rotation in the Cartan of SU(3) x SU(2): undone here, so that all components of a multiplet share one phase."""
    at = {}
    for i, (n, q, _, pr, _, r, lab) in enumerate(rows):
        if i not in swapped:
            at.setdefault((n, tuple(q.tolist()), tuple(map(int, pr)), tuple(r.tolist())), []).append(i)
    step = []
    for v in fl.fr[:3]:
        v = np.round(np.array(v, float) * 432).astype(int)
        got = {(tuple(b - a for a, b in zip(fl.f[i].lab, fl.f[j].lab, strict=True)), (eta[j] - eta[i]) % 1)
               for (n, q, *k), z in at.items() for i in z for j in at.get((n, tuple((np.array(q) + v).tolist()), *k), []) if not any(fl.f[i].r - fl.f[j].r)}
        assert len(got) == 1, got
        step.append(got.pop())
    m = np.array([s[0][:3] for s in step])
    for c in itertools.product(range(3), repeat=3):            # whole turns that make the solution a multiple of 1/8
        x = np.linalg.solve(m, [float(s[1]) + a for s, a in zip(step, c, strict=True)])
        if np.abs(8 * x - np.round(8 * x)).max() < 1e-6:
            x = [Fr(int(round(8 * t)), 8) for t in x]
            print("phases of the Standard Model roots", [str(s[1]) for s in step], "| Cartan rotation removed", [str(t) for t in x])
            return [(e - sum((t * k for t, k in zip(x, f.lab, strict=False)), Fr(0))) % 1 for e, f in zip(eta, fl.f, strict=True)]
    raise AssertionError("no rotation")


def main(key, out):
    which, row, order, tor = key.split(":")
    fl = pa.build(PATH[which], int(row), int(order), int(tor))
    d = export(fl)
    amp = setup(d)
    a = amp.al
    print("fields", len(fl.f), "twisted", sum(a.tw), "covariant lattice rank", a.rank, "det", a.det)
    left, right, fs = flips(amp)
    print("blocks flipped by N", left, "planes", right, "| flips that keep the lattice", [c for c, _ in fs])
    res = []
    for c, F in fs:
        try:
            g = Lift(amp, F)
            img, ph, w = g.fields()
        except (AssertionError, KeyError, StopIteration) as e:
            print(c, "no lift", repr(e)[:200])
            continue
        print(c, "W phase", w, "exchanged pairs", sum(i != j for i, j in enumerate(img)) // 2, "free", g.free)
        res.append((c, img, ph, w))
    roots = [np.array(v, float) for v in co.vectors(fl)]
    frame = [np.round(np.array(x, float) * 432) for x in fl.fr[:3]]
    amp.vec = d["vec"]
    amp.simple = np.array(roots)
    free, tors, mod, rf, rt = labels(amp)
    print("label group: free", free.shape[1], "torsion", mod)
    pick = [r for r in res if r[3] == Fr(1, 2)]
    lab = np.hstack([free, tors]).astype(object)
    from plane_exchange_action import N48, Action, flux

    act = Action(fl)
    print("their block and plane", act.block, act.plane)
    c, img, ph, w = pick[0]
    pairs = [(i, j) for i, j in enumerate(img) if i < j]
    eta = []
    for i, j in enumerate(img):
        if i == j:
            eta.append(ph[i])
        else:
            assert img[j] == i and (lab[i] == lab[j]).all()
            eta.append((((ph[i] + ph[j]) % 1) / 2 + (Fr(1, 2) if i > j else 0)) % 1)
    eta = aligned(eta, fl, d["f"], {i for p in pairs for i in p})
    theirs = [Fr(e, N48) for e in act.eta]
    print("my exchanged pairs", pairs, "| theirs", sorted((i, j) for i, j in act.pair.items() if i < j))
    n, odd, bad, rk = compare([*eta, w], [*theirs, Fr(1, 2)], lab, mod, pairs)
    print("comparison: relations", n, "| violated, not by a half", odd, "| violated by a half after the choice of signs", bad, "| signs fixed", rk)
    x = list(theirs)
    x[0] = (x[0] + Fr(1, 2)) % 1
    print("  control, one of their phases changed by a half:", compare([*eta, w], [*x, Fr(1, 2)], lab, mod, pairs)[1:3])
    cub = ru.cubic(fl)
    s = Counter((sum((eta[i] for i in t), Fr(0)) - w) % 1 for t in cub if not any(i in dict(pairs) or i in dict(p[::-1] for p in pairs) for i in t))
    print("cubic terms", len(cub), "without exchanged fields: sum of eta - W", dict(s))
    e48 = [int(e * N48) for e in eta]
    assert all((e * N48).denominator == 1 for e in eta)
    x = flux(act, e48)
    print("anomalies with my phases: residues", any(map(any, x["residues"])), x["hidden roots by level: [found], c x level"], "shift", x["shift c"])
    assert all((l3 @ np.ones(1) if False else True) for l3 in ())
    pickle.dump({"key": key, "free": free, "tor": tors, "mod": mod, "eta": eta, "etaW": w, "img": img, "root free": rf, "root tor": rt, "roots": np.array(roots), "frame": frame,
                 "lab": [f.lab for f in fl.f], "q": np.array([f.charge for f in fl.f]), "n": [f.n for f in fl.f], "r": [f.r.tolist() for f in fl.f], "pr": [list(map(int, f.pr)) for f in fl.f],
                 "gram": fl.lat.gram, "cubic": cub}, open(out, "wb"))
    print(f"{al.memory():.0f} MB")
    _ = itertools


if __name__ == "__main__":
    main(*sys.argv[1:])
