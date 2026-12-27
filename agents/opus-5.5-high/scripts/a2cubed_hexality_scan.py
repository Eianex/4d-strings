# ruff: noqa: E501
"""Proton hexality in the a2cubed contents: every character of order 6 of the exact label group G0 (task hexality).

Charges are taken modulo hypercharge. For a family-independent symmetry: w = charge of W, m = H_u H_d, x = L H_u, t = Q Q Q L.
Order 6 leaves two classes that forbid udd, QLd, LLe, L H_u, QQQL, uude and allow L L H_u H_u and the Yukawa couplings (see `table`):
  hexality            = matter parity (order 2) x baryon triality (order 3, w = m = x = 0, t != 0)
  R-hexality (R)      = matter parity           x an R symmetry (order 3, w != 0, m = -w, x = 2 w, t = 0): broken by the gravitino mass
A character qualifies when the net number of fields of each type is three with one charge (families) and zero otherwise: every extra
pair may then get a mass. All characters of order 2 and 3 are tried, then all products; D = 0 (Cartan, Fayet-Iliopoulos) by linear programmes.
No component of the hidden orientation is lost: a conserved element of the gauge group can be rotated into the Cartan torus.
Run: python FILE DEFINITIONS.json CHECK.jsonl OUT.jsonl ROW,ROW,... | all        (or: python FILE table)
"""

import itertools
import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np


def table(orders=range(2, 13)):
    """Family-independent symmetries of order n, by (w, m, x, t): colour = weak anomaly (levels 2, 2) gives 3 t = 8 w - 4 m (gauginos included)."""
    out = {}
    for n in orders:
        ok = []
        for w, m, x, t in itertools.product(range(n), repeat=4):
            if (2 * x - w) % n or (3 * t + 4 * m - 8 * w) % n:
                continue
            ops = {"udd": 2 * w - t + x - 2 * m, "QLd": x - m, "LLe": x - m, "LHu": x - w, "QQQL": t - w, "uude": 3 * w - t - 2 * m}
            if all(v % n for v in ops.values()):
                ok.append((w, m, x, t))
        out[n] = ok
    return out


# ------------------------------------------------------------------ characters
class Net:
    """Net number of fields of each type by phase, for many characters at once."""

    def __init__(self, g, ps):
        self.g, self.ps = g, ps
        self.div = g.div
        self.prs = sorted(g.pairs(), key=lambda p: (p[1] not in ps.FAM or p[1] == ps.L, len(g.set.get(p[0], [])) + len(g.set.get(p[1], []))))
        self.tag = [k for k, d in enumerate(g.div) if d]

    def types(self, x, n, w, ids, t):
        """x: (characters, all components) not needed: phases of the components `ids`, minus the eaten multiplets of type t."""
        g = self.g
        c = np.zeros((len(x), n), np.int16)
        if len(ids):
            p = np.rint(x @ self.co[n][ids].T).astype(np.int16) % n
            for q in range(n):
                c[:, q] = (p == q).sum(1)
        e = [k for k, s in enumerate(g.eat_type) if s == t]
        if e:
            p = np.rint(x @ self.eat[n][e].T).astype(np.int16) % n
            for q in range(n):
                c[:, q] -= (p == q).sum(1).astype(np.int16)
        return c

    def prepare(self, n):
        self.__dict__.setdefault("co", {})[n] = np.array([[int(v) % n for v in r] for r in self.g.co], np.float32)
        self.__dict__.setdefault("eat", {})[n] = np.array([[int(v) % n for v in r] for r in self.g.eat], np.float32).reshape(-1, len(self.div))

    def nets(self, chi, n):
        """Rows of chi that qualify by the net count, with the charges (w, q, u, d, l, e, extra doublet pair allowed)."""
        ps, g = self.ps, self.g
        w = np.array([sum(int(a) * int(b) for a, b in zip(r, g.w, strict=True)) % n for r in chi], np.int64) if len(chi) < 50 else \
            (chi.astype(np.int64) @ np.array([int(v) % n for v in g.w], np.int64)) % n
        x, alive, fam = chi.astype(np.float32), np.arange(len(chi)), {}
        for a, b in self.prs:
            ca, cb = (self.types(x[alive], n, w, g.set.get(t, []), t) for t in (a, b))
            j = (w[alive][:, None] - np.arange(n)) % n
            net = cb - np.take_along_axis(ca, j, 1)
            if a == b:
                ok = ~net.any(1)
            elif b == ps.L:
                # 3 of charge l, plus one H_d minus the partner of one H_u when mu is forbidden
                fam["Lnet"] = np.zeros((len(chi), n), np.int16)
                fam["Lnet"][alive] = net
                fam["Hu"], fam["Lall"] = np.zeros((len(chi), n), np.int16), np.zeros((len(chi), n), np.int16)
                fam["Hu"][alive], fam["Lall"][alive] = ca, cb
                ok = np.abs(net).sum(1) <= 5
            elif b in ps.FAM:
                ok = (net == 3).any(1) & (np.abs(net).sum(1) == 3)
                fam[b] = np.zeros(len(chi), np.int64)
                fam[b][alive] = net.argmax(1)
            else:
                ok = ~net.any(1)
            alive = alive[ok]
            if not len(alive):
                return []
        out = []
        for i in alive:
            q, u, d, e = (int(fam[t][i]) for t in (ps.Q, ps.U, ps.D, ps.E))
            ww = int(w[i])
            hu, hd = (ww - q - u) % n, (ww - q - d) % n
            le = (ww - e - hd) % n
            want = np.zeros(n, int)
            want[le] += 3
            if (hu + hd - ww) % n:
                want[hd] += 1
                want[(ww - hu) % n] -= 1
            if (fam["Lnet"][i] != want).any() or fam["Hu"][i][hu] < 1 or fam["Lall"][i][hd] < 1:
                continue
            out.append((int(i), {"w": ww, "m": (hu + hd) % n, "x": (le + hu) % n, "t": (3 * q + le) % n,
                                 "Q": q, "u": u, "d": d, "L": le, "e": e, "Hu": hu, "Hd": hd}))
        return out

    def scan(self, n, block=1 << 14):
        """Every character of prime order n that qualifies: [(chi, charges)] and the number tried."""
        self.prepare(n)
        size = [n if d == 0 or d % n == 0 else 1 for d in self.div]
        unit = np.array([1 if d == 0 or n == 1 else 1 for d in self.div])
        total, out = int(np.prod(size)), []
        for lo in range(0, total, block):
            chi = np.array(np.unravel_index(np.arange(lo, min(total, lo + block)), size)).T * unit
            out += [(chi[i].astype(int), c) for i, c in self.nets(chi, n)]
        return out, total


OPS = {"udd": lambda c: c["u"] + 2 * c["d"], "QLd": lambda c: c["Q"] + c["L"] + c["d"], "LLe": lambda c: 2 * c["L"] + c["e"], "LHu": lambda c: c["L"] + c["Hu"],
       "QQQL": lambda c: 3 * c["Q"] + c["L"], "uude": lambda c: 2 * c["u"] + c["d"] + c["e"]}


def forbids(c, n):
    return [k for k, f in OPS.items() if (f(c) - c["w"]) % n]


def good(c, n):
    yes = {"up": c["Q"] + c["u"] + c["Hu"], "down": c["Q"] + c["d"] + c["Hd"], "lepton": c["L"] + c["e"] + c["Hd"], "LLHH": 2 * c["L"] + 2 * c["Hu"]}
    return len(forbids(c, n)) == 6 and not any((v - c["w"]) % n for v in yes.values())


# ------------------------------------------------------------------ D = 0
def rational(y, dens=(1, 2, 3, 4, 6, 12, 60, 840, 27720, 10**6)):
    for d in dens:
        z = [Fr(float(v)).limit_denominator(d) for v in y]
        if max(abs(float(a) - b) for a, b in zip(z, y, strict=True)) < 1e-9:
            return z
    return None


class Flat:
    def __init__(self, g):
        from scipy.optimize import linprog
        self.g, self.lp = g, linprog

    def look(self, on):
        """Largest support of a D = 0 point among the neutral positions `on`; U(1) left; or a Farkas certificate."""
        g, n = self.g, len(on)
        a, b = g.A[:, on], g.b
        size = np.linalg.norm(b)
        z = self.lp(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a, a, -b], b_eq=np.zeros(len(a)),
                    bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs") if n else None
        if z is not None and z.status == 0:
            p = [i for i, y in zip(on, z.x[:n], strict=True) if y > 1e-6]
            left = g.r - int(np.linalg.matrix_rank(g.A[:, p], tol=1e-7))
            r = {"D": "possible", "on": len(p), "U1 left": left}
            off = [i for i in on if i not in p]
            if off and left:
                r["rank of the whole invariant set"] = int(np.linalg.matrix_rank(a, tol=1e-7))
            return r, p
        z = self.lp(b / size, A_ub=-a.T if n else None, b_ub=np.zeros(n) if n else None, bounds=[(-1, 1)] * len(b), method="highs")
        r = {"D": "impossible", "certificate y.xi": round(float(z.fun), 4), "least y.q": round(float((z.x @ a).min()), 8) if n else 0,
             "rank of the set": int(np.linalg.matrix_rank(a, tol=1e-7)) if n else 0}
        return r, None


def left_over(g, ps, p, c2, c3, on):
    """Integer U(1) charges that vanish on the vevs p; do the families or the Higgs feel them (net charge per type)?"""
    m = len(g.div)
    rel = [[int(v) for v in g.co[g.s[i]]] for i in p] + [[d * (i == j) for j in range(m)] for i, d in enumerate(g.div) if d]
    d, v = ps.smith(rel, m)
    v = np.array(v, dtype=object)
    free = [k for k in range(m) if d[k] == 0]
    val = (g.co @ v)[:, free]
    ev = (g.eat @ v)[:, free] if len(g.eat) else np.zeros((0, len(free)), object)
    wv = [int(sum(int(a) * int(b) for a, b in zip(g.w, v[:, k], strict=True))) for k in free]
    out = {}
    for a, b in g.pairs():
        net = Counter()
        for t, s in ((b, 1), (a, -1)):
            if a == b and s < 0:
                break
            for i in g.set.get(t, []):
                net[tuple(int(x) if s > 0 else w - int(x) for x, w in zip(val[i], wv, strict=True))] += s
            for k, ty in enumerate(g.eat_type):
                if ty == t:
                    net[tuple(int(x) if s > 0 else w - int(x) for x, w in zip(ev[k], wv, strict=True))] -= s
        if a == b:
            net = Counter({q: n - net[tuple(w - x for x, w in zip(q, wv, strict=True))] for q, n in net.items()})
        net = {str(k): n for k, n in net.items() if n}
        if net:
            out[str(b)] = net
    seen = sum(any(int(x) for x in val[g.s[i]]) for i in on)
    return {"W under them": wv, "net charges": out, "invariant fields charged under them (held off by D = 0)": seen,
            "neutral fields charged under them": sum(any(int(x) for x in val[i]) for i in g.s)}


# ------------------------------------------------------------------ one content
def content(row, known, defs):
    import a2cubed_check_models as cm
    import a2cubed_proton_sym as ps
    import a2cubed_rank_fields as rf
    o, t, fac = known[row]
    t0, f = time.time(), rf.load(defs, row, o, t)
    for mm in f.mult:
        del mm["odd"]
    g = ps.Group(f)
    net, fl = Net(g, ps), Flat(g)
    res = {"row": row, "torsion": t, "order": o, "factor": fac, "divisors": g.div, "W": [int(v) for v in g.w], "neutral": len(g.s)}
    w3 = all(3 * int(a) % d == 0 if d else a == 0 for a, d in zip(g.w, g.div, strict=True))
    res["W has order 3 in G0"] = bool(w3)
    two, n2 = net.scan(2)
    three, n3 = net.scan(3)
    par = [(c, q) for c, q in two if (q["m"], q["x"]) == (0, 1)]
    cls = {"hexality": [(c, q) for c, q in three if q["w"] == 0 and q["m"] == 0 and q["x"] == 0 and q["t"]],
           "R": [(c, q) for c, q in three if q["w"] and q["t"] == 0 and (q["m"] + q["w"]) % 3 == 0 and (q["x"] - 2 * q["w"]) % 3 == 0]}
    res["characters"] = {"tried order 2": n2, "tried order 3": n3, "family-independent, masses, order 2": len(two), "family-independent, masses, order 3": len(three), "matter parity": len(par),
                         "baryon triality": len(cls["hexality"]) // 2, "R order 3": len(cls["R"]) // 2}

    def flats(gens):
        return fl.look(g.even(gens))
    res["parity alone"] = dict(Counter(str(sorted((k, v) for k, v in flats([(c, 2)])[0].items() if k in ("D", "U1 left"))) for c, _ in par))
    net.prepare(6)
    for name, lst in cls.items():
        half = [(c, q) for c, q in lst if ps.canonical(c, 3)]
        r = res[name] = {"order 3 alone": dict(Counter(str(sorted((k, v) for k, v in flats([(c, 3)])[0].items() if k in ("D", "U1 left"))) for c, _ in half)),
                         "products": len(par) * len(half), "good charges": 0, "D": {}, "found": []}
        tab = Counter()
        for (c2, _), (c3, _) in itertools.product(par, half):
            chi = (3 * c2 + 2 * c3)[None]  # c2 / 2 + c3 / 3
            y = net.nets(chi, 6)
            if not y or not good(y[0][1], 6):
                continue
            r["good charges"] += 1
            gens = [(c2, 2), (c3, 3)]
            on = g.even(gens)
            z, p = fl.look(on)
            tab[z["D"], z.get("U1 left", -1)] += 1
            r["found"].append({"chi6": [int(v) % 6 for v in chi[0]], "charges / 6": y[0][1], "even": len(on), **z})
            if p is not None:
                r["found"][-1]["left"] = left_over(g, ps, p, c2, c3, on) if z["U1 left"] else {}
                r["found"][-1]["support"] = [[int(v) for v in g.comp[g.s[i]]] for i in p]
        r["D"] = {f"{a}, U(1) left {b}": n for (a, b), n in sorted(tab.items())}
        r["found"].sort(key=lambda v: (v["D"] != "possible", v.get("U1 left", 99)))
    res["seconds"], res["MB"] = round(time.time() - t0), round(cm.memory())
    return res


def main(defs, check, out, which):
    import a2cubed_proton_sym as ps
    known = ps.rows(check)
    done = {json.loads(x)["row"] for x in open(out, encoding="utf8")} if Path(out).exists() else set()
    for row in (list(known) if which == "all" else map(int, which.split(","))):
        if row in done:
            continue
        r = content(row, known, defs)
        print(row, "MB", r["MB"], "s", r["seconds"], r["characters"], "W3", r["W has order 3 in G0"], "\n   parity alone", r["parity alone"], *(
            f"\n   {k}: alone {r[k]['order 3 alone']} products {r[k]['products']} good {r[k]['good charges']} D {r[k]['D']}" for k in ("hexality", "R")), flush=True)
        with open(out, "a", encoding="utf8", newline="\n") as h:
            h.write(json.dumps(r, separators=(",", ":"), default=int) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "table":
        for n, v in table().items():
            print(n, len(v), v[:12])
    else:
        main(*sys.argv[1:])
