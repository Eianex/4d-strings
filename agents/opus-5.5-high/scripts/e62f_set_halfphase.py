# ruff: noqa: E501
"""Phases of the half turn with W -> -W of E62FC0CF2572 on every massless state, and the rule it gives for the neutral fields (task e62f-set).

Own extension of a2cubed_28_z4r_symmetry.Lift (other session, content 28): there every twist field goes to itself, here the map also exchanges two SU(3) factors, so the twisted ground
states move. The automorphism V_P -> e(xi(P)) V_(P F) is solved exactly mod 1. Checks: the twisted two-point function fixes one phase for all pairs; every exact cubic coefficient and a
sample of exact quartic ones obey lambda(g m) = phase lambda(m); two controls must fail.
Run: python FILE export AMP.pkl | rule AMP.pkl HALFTURN.pkl LABELS.pkl OUT.json | apply AMP.pkl OUT.json LABELS.pkl TERMS_CHAR.pkl CHAR...
"""

import itertools
import json
import pickle
import sys
import tempfile
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent.parent / "data"


def export(out, key="E62FC0CF2572"):
    import a2cubed_check_models as cm
    import a2cubed_rules as ru
    from allorders_labels import model

    m = model(key)
    cases = {k: v | {"432 chi": v.get("432 chi", [0] * 22)} for k, v in json.loads((DATA / "a2cubed_wide.json").read_text(encoding="utf8"))["cases"].items()}
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "defs.json"
        p.write_text(json.dumps({"cases": cases, "models": [m] * 21}), encoding="utf8")
        _, _, mod, fr = next(cm.models(str(p), 0, (m["order"],), (m["torsion"],), (0,)))
    fl = ru.Fields(0, mod, fr)
    rows = [(f.n, np.array(f.charge), np.array(f.odd), f.pr, f.ro, f.r, f.lab) for f in fl.f]
    from higher_couplings_run import allowed
    with open(out, "wb") as h:
        pickle.dump({"f": rows, "gram": fl.lat.gram, "nu": fl.lat.nu, "gr": mod.gr, "sig": mod.sig, "s": fl.s, "d": mod.d, "cubic": ru.cubic(fl), "quartic": allowed(fl, 4)}, h)
    print("states", len(rows), "twist states", mod.d)


def action(amp, F):
    """image, phase (picture -1), phase of W."""
    from a2cubed_28_z4r_symmetry import Lift

    g, al = Lift(amp, F), amp.al
    key, img, ph = {}, {}, {}
    for i, t in enumerate(al.tw):
        if not t:
            key[tuple(al.coef(al.vec(i)))] = i, Fr(0)
            key.setdefault(tuple(al.coef(al.vec(i)) @ al.NN), (i, al.eta(al.coef(al.vec(i)))))
    for i, t in enumerate(al.tw):
        if not t:
            k = al.coef(al.vec(i))
            j, e = key[tuple(k @ g.FF)]
            img[i], ph[i] = j, (g.xi(k) - e) % 1
    dq = g.xi(amp.Q[1][1]), g.xi(amp.Q[-1][1])
    assert dq[0] == dq[1], "supercharge phases"
    ket = {i: amp.tket(i, -1) for i in amp.T}
    b0 = al.b0 @ F
    at = {tuple(np.round(v[0]).astype(int).tolist()): i for i, v in ket.items()}
    rel = {}
    for i, (b, tp) in ket.items():
        n = al.sect(b)
        img[i] = j = at[tuple(np.round(b @ F).astype(int).tolist())]
        rel[i] = (g.xi(n) + al.c(n @ g.FF, b0) + tp - ket[j][1]) % 1
    val = set()
    for a, b in itertools.product(amp.T, repeat=2):
        n = amp.section(amp.K0 - amp.tket(a, 1)[0] - ket[b][0])
        x, y = img[a], img[b]
        val.add((amp.kappa[a] - amp.kappa[x] + al.c(n, ket[b][0]) + ket[b][1] - al.c(n @ g.FF, ket[y][0]) - ket[y][1] - g.xi(n) - rel[a] - rel[b]) % 1)
    assert len(val) == 1, ("twisted two-point function", val)
    phi = val.pop() / 2
    for i in amp.T:
        ph[i] = (rel[i] + phi - dq[0]) % 1
    n = len(al.tw)
    return [img[i] for i in range(n)], [ph[i] for i in range(n)], (-2 * dq[0]) % 1


def test(img, ph, w, coef):
    c, bad = Counter(), 0
    for m, z in coef.items():
        t = tuple(sorted(img[i] for i in m))
        d = float((sum(ph[i] for i in m) - w) % 1)
        z2 = coef.get(t)
        if z2 is None:
            c["image not in the list"] += 1
            continue
        good = abs(np.exp(2j * np.pi * d) * z2 - z) < 1e-6
        bad += not good
        c[("same monomial, " + ("allowed" if min(d, 1 - d) < 1e-9 else "forbidden") if t == m else "other monomial") + (", zero" if abs(z) < 1e-6 else ", not zero")] += 1
    return bad, dict(sorted(c.items()))


def rule(path, half, labels, out):
    import mpmath as mp
    from a2cubed_28_z4r_symmetry import setup
    from e62f_set_rules import Content, guard, memory
    from higher_couplings_algebra import DIM

    guard()
    d = pickle.load(open(path, "rb"))
    amp = setup(d)
    al = amp.al
    c3 = {tuple(sorted(t)): complex(amp.cubic(t)) for t in d["cubic"]}
    s, c4 = mp.mpf("1e-10"), {}
    for q in d["quartic"]:
        tw = [i for i in q if al.tw[i]]
        ev = [i for i in q if not al.tw[i]]
        if len(tw) == 4:
            continue
        z, _ = amp.quartic((*tw, *ev) if tw else q, s, s * 7 / 10)
        c4[tuple(q)] = complex(z) / 2 / np.pi
    print("exact coefficients: cubic", len(c3), "quartic with 0 or 2 twist fields", len(c4), "of", len(d["quartic"]), f"{memory():.0f} MB", flush=True)
    c = Content(labels, 0)
    lab = {}
    for i, f in enumerate(d["f"]):
        lab.setdefault((tuple(f[0]), tuple(int(x) for x in f[1]), tuple(-int(x) for x in f[5])), []).append(i)
    res = []
    for m in pickle.load(open(half, "rb")):
        if m["kind"][0] != "1" or m["kind"].count("-") != 1:  # only the half turn of one right plane is lifted here
            print(m["kind"], "not lifted: not a half turn of one plane", flush=True)
            continue
        i = m["kind"].index("-") - 1
        F = np.eye(DIM)
        F[:22, :22] = m["f"]
        F[22 + 2 * i : 24 + 2 * i, 22 + 2 * i : 24 + 2 * i] = [[0, 1], [1, 0]]
        try:
            img, ph, w = action(amp, F)
        except AssertionError as e:
            print(m["kind"], "no lift", e, flush=True)
            continue
        ph2 = [ph[0] + Fr(1, 2), *ph[1:]]
        print(m["kind"], "W phase", w, "| cubic: violations", test(img, ph, w, c3), "| quartic:", test(img, ph, w, c4), "| controls: W + 1/2", test(img, ph, w + Fr(1, 2), c3)[0], test(img, ph, w + Fr(1, 2), c4)[0], "one field changed", test(img, ph2, w, c3)[0], test(img, ph2, w, c4)[0], flush=True)
        res.append({"kind": m["kind"], "image": img, "phase": [str(x) for x in ph], "W": str(w)})
    # states of the amplitude code that belong to each component of the label file (several if labels coincide)
    names = {}
    for j in range(len(c.comp)):
        names[c.name[j]] = lab.get((tuple(int(x) for x in c.g[j]), tuple(int(x) for x in c.q[j]), tuple(int(x) for x in c.r[j])), [])
    print("components with 1, 2, ... states", Counter(map(len, names.values())))
    with open(out, "w", encoding="utf8") as h:
        json.dump({"actions": res, "states": names, "cubic": [[*k, abs(v)] for k, v in c3.items()], "quartic": [[*k, abs(v)] for k, v in c4.items()]}, h)


def apply(path, phases, labels, terms, *chars):
    """Terms of W and entries of the matrices (to 6 vevs) that the half turn forbids: same monomial, wrong phase."""
    from e62f_set_rules import Content, guard

    guard()
    d, h = pickle.load(open(path, "rb")), json.load(open(phases, encoding="utf8"))
    q = np.array([f[1] for f in d["f"]], dtype=np.int64)
    acts = {(tuple(a["image"]), tuple(a["phase"])): a["W"] for a in h["actions"]}
    acts = [(img, [Fr(x) for x in ph], Fr(w)) for (img, ph), w in acts.items()]
    for ch in chars:
        c = Content(labels, int(ch))
        t = pickle.load(open(terms.replace("CHAR", ch), "rb"))
        st, sm = [h["states"][n][0] for n in c.name], np.array(c.d["sm"], dtype=np.int64)
        steps = [i * sm[0] + j * sm[1] + k * sm[2] for i in range(3) for j in range(3) for k in range(2)]
        at = {(d["f"][i][0], tuple(q[i].tolist()), tuple(int(x) for x in d["f"][i][5])): i for i in range(len(q))}
        legs = lambda j: [i for z in steps if (i := at.get((d["f"][st[j]][0], tuple((q[st[j]] - z).tolist()), tuple(int(x) for x in d["f"][st[j]][5])))) is not None]  # noqa: E731, B023

        def look(s):
            out = set()
            for img, ph, w in acts:
                same = sorted(img[x] for x in s) == sorted(s)
                out.add("relates two" if not same else "allowed" if (sum(ph[x] for x in s) - w) % 1 == 0 else "FORBIDDEN")
            return "FORBIDDEN" if "FORBIDDEN" in out else "allowed" if "allowed" in out else "relates two"

        n, e = Counter(), Counter()
        for r in t["W"]:
            for x in r:
                n[look([st[c.v[i]] for i in x])] += 1
        for f in t["entries"]:
            for k in range(7):
                for x in c.terms(f, k):
                    v = [st[c.v[i]] for i in x]
                    s = next(s for s in itertools.product(*(legs(j) for j in f)) if not q[[*s, *v]].sum(0).any())
                    e[look([*s, *v])] += 1
        print("character", ch, "terms of W to degree 8", dict(n), "| terms of the entries to 6 vevs", dict(e), flush=True)


if __name__ == "__main__":
    {"export": export, "rule": rule, "apply": apply}[sys.argv[1]](*sys.argv[2:])
