# ruff: noqa: E501
"""What a2cubed_hexality_scan.py leaves open (task hexality).

1 exact: every product with good charges that is not a vacuum gets an integer proof. D = 0 in the integer coordinates of the free part of G0:
  sum |v|^2 q = - T, T = trace over all chiral fields. "impossible": y with y.q >= 0 on the invariant fields and y.T > 0 (checked in integers).
  "U(1) left": integer rank of the invariant fields; fields held off by D = 0 get y with y.T = 0, y.q >= 0, y.q > 0 on them.
2 defects: products parity x triality whose charges leave extra pairs massless: least number of such pairs with a D-flat set that breaks all U(1).
4 classes: every family-independent symmetry of order 2 and 3 that allows all extra masses, by class, with its D-flatness.
3 lifts: characters of order 4 and 9 that act on the families as parity and triality (they differ on heavy fields only), alone and multiplied.
Run: python FILE DEFINITIONS.json CHECK.jsonl OUT.jsonl STEPS(e.g. 124) ROW,ROW,... | all
"""

import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_hexality_scan as hs
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np
from scipy.optimize import linprog

DIM3 = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 1): 8, (2, 0): 6, (0, 2): 6}


class Exact:
    def __init__(self, g):
        self.g = g
        self.free = [k for k, d in enumerate(g.div) if d == 0]
        self.q = np.array([[int(x) for x in g.co[i]] for i in g.s], dtype=object)[:, self.free]
        dim = [DIM3[t[0], t[1]] * (t[2] + 1) for t in g.type]
        self.T = sum(n * np.array([int(x) for x in r], dtype=object) for n, r in zip(dim, g.co, strict=True))[self.free]

    def rank(self, on):
        return len(ps.echelon([[int(x) for x in self.q[i]] for i in on])) if len(on) else 0

    def round(self, y, on, test):
        for d in (1, 2, 3, 4, 6, 12, 60, 840, 27720, 10**5, 10**7):
            z = hs.rational(y / max(1e-300, np.abs(y).max()), (d,))
            if z is None:
                continue
            m = int(np.lcm.reduce([v.denominator for v in z]))
            z = np.array([int(v * m) for v in z], dtype=object)
            v = [int(self.q[i] @ z) for i in on]
            if test(v, int(self.T @ z)):
                return [int(x) for x in z]
        return None

    def impossible(self, on):
        a, t, r = self.q[on].astype(float).reshape(len(on), -1), self.T.astype(float), len(self.free)
        s = np.abs(t).max()
        z = linprog(np.ones(2 * r), A_ub=np.c_[-a, a] if len(on) else None, b_ub=np.zeros(len(on)) if len(on) else None, A_eq=np.r_[t, -t][None] / s, b_eq=[1.0], method="highs-ds")
        if z.status:
            return None
        return self.round(z.x[:r] - z.x[r:], on, lambda v, t: min(v, default=0) >= 0 and t > 0)

    def held_off(self, on, off):
        """One integer y that proves v = 0 for all of `off`."""
        a, t, r = self.q[on].astype(float), self.T.astype(float), len(self.free)
        i = [on.index(k) for k in off]
        b = np.zeros(len(on))
        b[i] = -1
        z = linprog(np.ones(2 * r), A_ub=np.c_[-a, a], b_ub=b, A_eq=np.r_[t, -t][None] / np.abs(t).max(), b_eq=[0.0], method="highs-ds")
        if z.status:
            return None
        return self.round(z.x[:r] - z.x[r:], on, lambda v, t: min(v) >= 0 and t == 0 and min(v[k] for k in i) > 0)

    def proof(self, on, p):
        """Exact reason why the invariant set `on` gives no vacuum; p: support found by the scan (None: D = 0 impossible)."""
        r = len(self.free)
        if p is None:
            y = self.impossible(on)
            return {"D = 0 impossible": y is not None, "y": y}
        if self.rank(on) < r:
            return {"rank of the invariant fields": self.rank(on), "needed": r}
        off = [k for k in on if k not in p]
        y = self.held_off(on, off) if off else None
        return {"held off by D = 0": len(off), "y": y, "rank of the others": self.rank(p), "needed": r}


def defects(net, chi, c, n):
    """Extra pairs that the symmetry keeps massless (per type), if the families with charges c are there; else None."""
    g, out = net.g, {}
    x, w = chi[None].astype(np.float32), np.array([c["w"]])
    fam = {ps.Q: "Q", ps.U: "u", ps.D: "d", ps.E: "e", ps.L: "L"}
    for a, b in net.prs:
        ca, cb = (net.types(x, n, w, g.set.get(t, []), t)[0].astype(int) for t in (a, b))
        cr = ca[(c["w"] - np.arange(n)) % n]  # conjugates by the charge of the partner they can take
        if a == b:
            bad = int(np.abs(ca - cr).sum()) // 2
        else:
            lone = cb - np.minimum(cb, cr)
            if b in fam:
                if lone[c[fam[b]]] < 3:
                    return None
                lone[c[fam[b]]] -= 3
            if b == ps.L and (ca[c["Hu"]] < 1 or cb[c["Hd"]] < 1):
                return None
            bad = int(lone.sum())
        if bad:
            out[fam.get(b, str(b))] = bad
    return out


def joint(c2, q2, c3, q3):
    chi = (3 * c2 + 2 * c3) % 6
    return chi, {k: (3 * q2[k] + 2 * q3[k]) % 6 for k in q2}


def lifts(net, n, parents, block=1 << 14):
    """Characters of order n = p^2 with chi mod p in parents: rows that qualify."""
    p, g = {4: 2, 9: 3}[n], net.g
    net.prepare(n)
    size = [p if d == 0 or d % p == 0 else 1 for d in g.div]
    total, out = int(np.prod(size)), []
    wv = np.array([int(v) % n for v in g.w], np.int64)
    for c in parents:
        for lo in range(0, total, block):
            chi = np.array(np.unravel_index(np.arange(lo, min(total, lo + block)), size)).T * p + c
            for k, d in enumerate(g.div):
                if d:
                    chi = chi[chi[:, k] * d % n == 0]
            chi = chi[chi @ wv % n == 0]
            if len(chi):
                out += [(chi[i].astype(int), q) for i, q in net.nets(chi, n)]
    return out, total * len(parents)


def study(row, known, defs, steps):
    o, t, _ = known[row]
    t0, f = time.time(), rf.load(defs, row, o, t)
    for mm in f.mult:
        del mm["odd"]
    g = ps.Group(f)
    net, fl, ex = hs.Net(g, ps), hs.Flat(g), Exact(g)
    res = {"row": row, "steps": steps}
    two, three = net.scan(2)[0], net.scan(3)[0]
    par = [(c, q) for c, q in two if (q["m"], q["x"]) == (0, 1)]
    bt = [(c, q) for c, q in three if q["w"] == q["m"] == q["x"] == 0 and q["t"] and ps.canonical(c, 3)]
    net.prepare(6)
    if "4" in steps:
        names = {(1, 1, 0): "matter parity", (1, 0, 0): "acts on heavy fields only"}
        tab = {}
        for n, lst in ((2, two), (3, three)):
            for c, q in lst:
                if not ps.canonical(c, n):
                    continue
                if n == 2:
                    k = names.get((1, q["x"], q["t"]), "order 2, other")
                    k = k if q["m"] == 0 else "order 2, mu forbidden"
                elif q["w"]:
                    k = "order 3, R symmetry"
                    k += " that forbids udd, QQQL, uude" if {"udd", "QQQL", "uude"} <= set(hs.forbids(q, 3)) else ""
                elif q["m"]:
                    k = "order 3, mu forbidden"
                else:
                    k = ("acts on heavy fields only" if not q["x"] else "R3 (udd forbidden, QQQL allowed)") if not q["t"] else \
                        "baryon triality" if not q["x"] else "lepton triality" if q["x"] == q["t"] else "B + L - 2Y"
                    k = f"order 3, {k}"
                e = tab.setdefault(k, {"characters": 0, "D = 0 possible": 0, "D = 0, only the Standard Model (Cartan)": 0})
                r = fl.look(g.even([(c, n)]))[0]
                e["characters"] += 1
                e["D = 0 possible"] += r["D"] == "possible"
                e["D = 0, only the Standard Model (Cartan)"] += r.get("U1 left", 9) == 0
        res["family-independent symmetries that allow every extra mass"] = tab
    if "1" in steps or "2" in steps:
        tab, best, proofs, bad = Counter(), None, [], 0
        for (c2, q2), (c3, q3) in itertools.product(par, bt):
            chi, c = joint(c2, q2, c3, q3)
            assert hs.good(c, 6)
            z = defects(net, chi, c, 6)
            if z is None:
                tab["families without the charges"] += 1
                continue
            on = g.even([(c2, 2), (c3, 3)])
            n = sum(z.values())
            if n and "2" not in steps:
                continue
            r, p = fl.look(on)
            left = r.get("U1 left", -1)
            tab[f"massless extra pairs {n}, " + ("D = 0 impossible" if p is None else f"U(1) left {left}")] += 1
            if left == 0 and (best is None or n < best["n"]):
                best = {"n": n, "pairs": z, "chi6": [int(v) for v in chi], "charges / 6": c, "even": len(on), "on": len(p)}
            if n == 0 and left:
                y = ex.proof(on, p)
                ok = bool(y.get("y")) or y.get("rank of the invariant fields", 99) < y.get("needed", 0)
                bad += not ok
                proofs.append({"chi6": [int(v) for v in chi], **y})
        res["products"] = dict(sorted(tab.items()))
        res["least massless extra pairs with D = 0 and only the Standard Model (Cartan)"] = best
        res["exact proofs"], res["without proof"] = proofs, bad
    if "3" in steps:
        triv = lambda q: (q["w"], q["m"], q["x"], q["t"]) == (0, 0, 0, 0)  # noqa: E731
        out = {}
        for n, lst, p in ((4, two, 2), (9, three, 3)):
            pr = [c for c, q in lst if triv(q) and c.any() and ps.canonical(c, p)]
            fine = [c for c in pr if fl.look(g.even([(c, p)]))[0]["D"] == "possible"]
            got, tried = lifts(net, n, fine)
            want = [(c, q) for c, q in got if (q["m"], q["w"]) == (0, 0) and ((n == 4 and q["x"] == 2) or (n == 9 and q["x"] == 0 and q["t"] in (3, 6)))]
            out[n] = want
            res[f"order {n}"] = {"parents trivial on the light fields": len(pr), "with D = 0 possible": len(fine), "tried": tried, "act as wanted": len(want),
                                 "flat": sum(fl.look(g.even([(c, n)]))[0].get("U1 left", 9) == 0 for c, _ in want) if len(want) < 3000 else None}
            print("   ", row, "order", n, res[f"order {n}"], f"{time.time() - t0:.0f} s", flush=True)
        # products: at least one factor of order 4 or 9. Joint net count in Z_36
        net.prepare(36)
        tab, found = Counter(), []
        A = [(c, q, 4) for c, q in out[4]] + [(2 * c, q, 4) for c, q in par]
        B = [(c, q, 9) for c, q in out[9]] + [(3 * c, q, 9) for c, q in bt]
        fa = [(c, n) for c, _, n in A if fl.look(g.even([(c, n)]))[0]["D"] == "possible"]
        fb = [(c, n) for c, _, n in B if fl.look(g.even([(c, n)]))[0]["D"] == "possible"]
        res["products of lifts"] = {"order 4 side": len(fa), "order 9 side": len(fb)}
        for b, _ in fb:
            for lo in range(0, len(fa), 256):
                part = [a for a, _ in fa[lo:lo + 256]]
                chis = np.array([(9 * a + 4 * b) % 36 for a in part], np.int64)
                for i, c in net.nets(chis, 36):
                    if not hs.good(c, 36):
                        continue
                    a = part[i]
                    r, p = fl.look(g.even([(a, 4), (b, 9)]))
                    old = not (a % 2).any() and not (b % 3).any()
                    tab[("order 6, " if old else "new, ") + ("D = 0 impossible" if p is None else f"U(1) left {r['U1 left']}")] += 1
                    if not old and p is not None:
                        found.append({"chi36": [int(v) for v in chis[i]], "charges / 36": c, "left": r["U1 left"], "on": len(p)})
        found.sort(key=lambda v: v["left"])
        res["products of lifts"] |= {"good charges": dict(tab), "best": found[:4]}
    res["seconds"], res["MB"] = round(time.time() - t0), round(cm.memory())
    return res


def main(defs, check, out, steps, which):
    known = ps.rows(check)
    done = {json.loads(x)["row"] for x in open(out, encoding="utf8")} if Path(out).exists() else set()
    for row in (list(known) if which == "all" else map(int, which.split(","))):
        if row in done:
            continue
        r = study(row, known, defs, steps)
        print(row, {k: v for k, v in r.items() if k not in ("exact proofs", "row", "steps")}, flush=True)
        with open(out, "a", encoding="utf8", newline="\n") as h:
            h.write(json.dumps(r, separators=(",", ":"), default=int) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
