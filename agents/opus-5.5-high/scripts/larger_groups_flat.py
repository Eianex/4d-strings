"""Test 2 of local-larger-groups, first half: can Standard Model singlets break the larger group?

Like z3xz6_sib_flat.py, but only the roots NEUTRAL under SU(3) x SU(2) x U(1)_Y are averaged over
(their Weyl group), so the charges under the broken part of the group stay in the condition:
sum x_M u_M = - Tr u, x >= 0, on every direction of the Cartan torus orthogonal to those roots.
Exact: a rational solution with the largest support, or a Farkas vector. Then, with that support:
Cartan directions left (4 = the Standard Model), and roots with Standard Model charge that no
allowed component can break (orthogonal to all of them and joined to none).
Necessary conditions; the non-abelian ones are in larger_groups_deep.py.
Run: PYTHONPATH=CHECK_SCRIPTS python FILE SPECTRA TABLE OUT
"""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from math import gcd

import numpy as np
import z3xz6_sib_flat as sf
from larger_groups_table import unit


class Model:
    """Integer charges; roots split in Standard Model (gluons and W), neutral (hidden) and rest."""

    def __init__(self, d, r):
        f = d["fermions"]
        self.n = np.array([x[2] for x in f])
        self.qi = np.array([x[3:] for x in f], np.int64)
        self.ri = np.array([v[2:] for v in d["vectors"]], np.int64)
        import z3xz6_check_content as ct
        import z3xz6_sib_hyper as hy

        self.q, self.r = ct.embed(hy.full(self.qi)), ct.embed(hy.full(self.ri))
        a, b, w = (np.array(x) for x in r["a, b, w"])
        y = np.array(r["Y"])
        sm = np.array([a, b, a + b, w])
        sm = np.vstack([sm, -sm])
        self.sm = np.abs(self.r[:, None] - sm[None]).max(2).min(1) < 1e-4
        assert self.sm.sum() == 8, self.sm.sum()
        m = np.array([*(2 * x / (x @ x) for x in (a, b, w)), y])
        self.neutral = np.abs(self.q @ m.T).max(1) < 1e-3
        self.hid = np.abs(self.r @ m.T).max(1) < 1e-3
        self.rest = ~self.sm & ~self.hid
        self.u = unit(np.r_[self.q @ y, self.r @ y])
        have = set(map(tuple, self.qi.tolist()))
        for i in np.flatnonzero(self.neutral):  # T3 = 0 of triplets, zero weights of octets
            if any(tuple(self.qi[i] + x) in have for x in self.ri[self.sm]):
                self.neutral[i] = False
        # integer generators of the Cartan torus orthogonal to the hidden roots
        span = np.vstack([self.qi, self.ri])
        _, piv = sf.rref([[Fr(int(t)) for t in c] for c in span.T])
        self.rank, ba = len(piv), span[piv]
        ker = sf.nullspace(
            (self.ri[self.hid] @ sf.G18 @ ba.T).tolist() or [[0] * len(piv)], len(piv)
        )
        t = np.array(ker, dtype=object) @ ba.astype(object)
        ui = self.qi.astype(object) @ sf.G18.astype(object) @ t.T
        g = [gcd(*map(int, c)) or 1 for c in ui.T]
        self.ui = np.array([[int(x) // k for x, k in zip(c, g, strict=True)] for c in ui], object)
        self.tr = [int(x) for x in self.n.astype(object) @ self.ui]

    def unbroken(self, idx):
        """Roots outside the Standard Model and hidden groups that no component of idx breaks."""
        g = sf.G18
        out = []
        have = set(map(tuple, self.qi[idx].tolist()))
        for k in np.flatnonzero(self.rest):
            x = self.ri[k]
            if (self.qi[idx] @ g @ x).any():
                continue
            if any(tuple(np.array(q) + s * x) in have for q in have for s in (1, -1)):
                continue
            out.append(int(k))
        return out


def test(m):
    idx = np.flatnonzero(m.neutral)
    by = defaultdict(list)
    for i in idx:
        by[tuple(int(a) for a in m.ui[i])].append(int(i))
    us = [u for u in by if any(u)]
    out = {"singlets": int(m.n[idx].sum()), "Cartan": len(m.tr), "charges": len(us)}
    # geometry: roots that no candidate at all can break
    out["never broken roots"] = len(m.unbroken(idx))
    ans, x = sf.largest([list(u) for u in us], [-t for t in m.tr])
    if ans == "no":
        op = sf.simplex([list(u) for u in us], list(m.tr))[0]
        return {**out, "result": "no", "farkas": [str(a) for a in x], "opposite sign": op}
    sup = [us[j] for j in x]
    out["support"] = len(sup)
    out["Cartan left"] = len(m.tr) - sf.rank(sup)
    comp = [i for u in [*sup, *(v for v in by if not any(v))] for i in by[u]]
    out["roots left"] = len(m.unbroken(comp))
    out["components"] = int(m.n[comp].sum())
    ok = out["Cartan left"] == 4 and not out["roots left"]
    out["result"] = "yes" if ok else "not down to the Standard Model"
    return out


def main(spectra, table, out):
    want = defaultdict(list)
    for t in open(table, encoding="utf8"):
        r = json.loads(t)
        if r["same as"] == [r["row"], *r["model"][1:]]:
            want[tuple(r["model"])].append(r)
    stat, res = Counter(), []
    for line in open(spectra, encoding="utf8"):
        if line[:20].split('"')[3] not in {k[0] for k in want}:
            continue
        d = json.loads(line)
        for r in want.get((d["name"], d["torsion"], d["lift"]), ()):
            x = test(Model(d, r))
            stat[x["result"]] += 1
            res.append({**{k: r[k] for k in ("row", "model", "kY")}, **x})
            print(
                r["row"],
                r["model"],
                round(r["kY"], 2),
                r["group"],
                {**x, "farkas": None},
                flush=True,
            )
    print(dict(stat))
    with open(out, "w", encoding="utf8", newline="\n") as f:
        for r in res:
            f.write(json.dumps(r) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
