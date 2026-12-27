# ruff: noqa: E501
r"""F equations at EVERY degree against unknowns, for the characters that keep the light spectrum (task m16).  Whole numbers, no coefficient.

A field X of class t gives an equation F_X = 0 if some product of vevs of the set S, of any degree, has its label.  Unknowns: vevs on, less one per broken charge (D = 0 fixes the size, the gauge the phase).
Programme: maximise  |S| - (equations with a term)  over all subsets S of the class-0 fields with D = 0 in the charges and every charge broken.  Terms are added when a solution switches them on, found by an
integer programme without bound on the degree, so the final maximum is over all degrees.  Hidden non-abelian generators only take unknowns away (and may give relations if their root has class t): done afterwards by `exact`.
Run: python FILE DEFS.json CACHE.jsonl HIDDEN.jsonl PAIR.json OUT.jsonl SCRATCH SECONDS [KEY,KEY]      SECONDS = 0: only the count with every class-0 field on
"""

import json
import sys
import time

import generic_count_rank as gr
import numpy as np
import scipy.sparse as sp
from generic_count_lib import inside
from relations3_hidden import load
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

SEED = 6
FI = 1 / (48 * np.pi**2)


class Terms:
    """Products of any degree: supports of least size for each class-t label."""

    def __init__(self, r, zero, right=None):
        self.co, self.d, self.w, self.zero = np.array(r["co"]), np.array(r["div"]), np.array(r["w"]), list(zero)
        self.open, self.right = 0, right                                     # right: right-moving charges of the fields; their sum over a term is at most -6 (least degree of a term)

    def any(self, on, label, seconds=30, fields=()):
        """Support (positions in ZERO) of an allowed product of the fields ON (positions) with LABEL, any degree, or None."""
        f = self.d == 0
        tgt = self.w - label
        a = self.co[[self.zero[i] for i in on]].T.astype(float)
        n = len(on)
        if linprog(np.zeros(n), A_eq=a[f], b_eq=tgt[f], bounds=[(0, None)] * n, method="highs").status == 2:
            return None
        tor = np.flatnonzero(~f)
        z = np.zeros((len(self.d), len(tor)))
        z[tor, range(len(tor))] = -self.d[tor]
        A = np.c_[a, z]
        c = np.r_[np.ones(n), np.zeros(len(tor))]
        for cap in (12, 40, 400):
            con = [LinearConstraint(A, tgt, tgt), LinearConstraint(c[None], 0, cap)]
            if self.right is not None:
                con.append(LinearConstraint(np.c_[self.right[[self.zero[i] for i in on]].T, np.zeros((3, len(tor)))], -np.inf, -6 - self.right[list(fields)].sum(0)))
            s = milp(c, constraints=con, integrality=np.ones(len(c)), bounds=Bounds(np.r_[np.zeros(n), np.full(len(tor), -9999)], np.r_[np.full(n, cap), np.full(len(tor), 9999)]), options={"time_limit": seconds, "mip_rel_gap": 0.5})
            if s.x is not None:
                return tuple(on[i] for i in np.flatnonzero(np.round(s.x[:n])))
            if s.status != 2:
                self.open += 1                                               # not decided: counted as a field without equation, the bound stays valid
                return None
        return None


class Best:
    def __init__(self, ct, r, x, lab):
        self.ct, self.zero, self.X = ct, x["zero"], x["class t"]
        neu = [int(j) for j in ct.neu]
        self.pos = [neu.index(j) for j in self.zero]
        self.t = Terms(r, self.zero, ct.m.c.r)
        self.lab = {}                                                        # different labels of the class-t fields and how many fields each has
        for j in self.X:
            self.lab.setdefault((*self.t.co[j], *ct.m.c.r[j].tolist()), []).append(j)
        self.sup = {k: set() for k in self.lab}
        self.cuts, self.nogood = [], []
        t = gr.Terms(lab, 0, [ct.m.c.name[j] for j in self.zero])            # products of up to SEED vevs
        for k, js in self.lab.items():
            for n in range(1, SEED + 1):
                for w in t.rows([js[0]], n):
                    v = frozenset(int(i) for i in w)
                    if not any(set(u) <= v for u in self.sup[k]):
                        self.sup[k].add(tuple(sorted(v)))
        b, at = ct.m.lattice(self.zero), {j: i for i, j in enumerate(self.zero)}
        self.r0, self.rt = [], []                                            # hidden roots of class 0 and of class t: arrows between fields
        for row, e in getattr(ct, "gen", None) or ct.generators():
            z, w = inside(b, row), inside(b, ct.m.t - np.array(row))
            if z or w:
                ar = [(at[neu[k]], neu[j]) for j, k in zip(*np.nonzero(np.abs(e) > 1e-9), strict=True) if neu[k] in at]
                (self.r0 if z else self.rt).append(ar)

    def solve(self, seconds, floor=None):
        n, ks = len(self.zero), list(self.lab)
        rows = []
        for z, k in enumerate(ks):
            rows += [([(2 * n + z, 1), *((i, -1) for i in s)], 1 - len(s), np.inf) for s in self.sup[k]]
        q, d0 = self.ct.dq[self.pos].T, self.ct.dt * FI
        rows += [([(n + i, a[i]) for i in np.flatnonzero(np.abs(a) > 1e-12)], b, b) for a, b in zip(q, d0, strict=True) if np.abs(a).max() > 1e-12]
        for i in range(n):
            rows += [([(n + i, 1), (i, -1)], -np.inf, 0), ([(i, 1e-4), (n + i, -1)], -np.inf, 0)]
        rows += [([(i, 1) for i in c], 1, np.inf) for c in self.cuts]
        rows += [([(i, -1 if i in on else 1) for i in range(n)], 1 - len(on), np.inf) for on in self.nogood]
        m, at = 2 * n + len(ks), {j: i for i, j in enumerate(self.zero)}
        of = {j: 2 * n + z for z, k in enumerate(ks) for j in self.lab[k]}
        c = np.r_[-np.ones(n), np.zeros(n), [len(self.lab[k]) for k in ks]].tolist()
        for ar in self.rt:                                                   # a root of class t: one relation if it moves the vevs into some equation
            w = [(m + 1 + i, a, of[j]) for i, (a, j) in enumerate(ar) if j in of]
            rows += [r for v, a, z in w for r in (([(v, 1), (a, -1)], -np.inf, 0), ([(v, 1), (z, -1)], -np.inf, 0))]
            rows.append(([(m, 1), *((v, -1) for v, *_ in w)], -np.inf, 0))
            m += 1 + len(w)
            c += [-1] + [0] * len(w)
        for ar in self.r0:                                                   # a root of class 0 that keeps the set: one direction less
            w = [(m + 1 + i, a, at[j]) for i, (a, j) in enumerate(ar) if j in at]
            rows += [r for v, a, z in w for r in (([(v, 1), (a, -1)], -np.inf, 0), ([(v, 1), (z, 1)], -np.inf, 1))]
            rows.append(([(m, 1), *((v, 1) for v, *_ in w)], 1, np.inf))
            m += 1 + len(w)
            c += [1] + [0] * len(w)
        if floor is not None:
            rows.append(([(i, -v) for i, v in enumerate(c) if v], floor, np.inf))
        R, C, V = zip(*((k, v, a) for k, (it, _, _) in enumerate(rows) for v, a in it), strict=True)
        integ = np.zeros(m)
        integ[:n] = 1
        s = milp(c, constraints=LinearConstraint(sp.csr_matrix((V, (R, C)), shape=(len(rows), m)), [a for _, a, _ in rows], [b for *_, b in rows]), integrality=integ, bounds=Bounds(0, 1), options={"time_limit": seconds, "mip_rel_gap": 0})
        bound = -s.mip_dual_bound if s.mip_dual_bound is not None else np.inf
        return (None if s.x is None else [i for i in range(n) if s.x[i] > 0.5]), bound, s.status

    def fill(self, on):
        """Terms that ON switches on and are not listed; number of new ones."""
        new = 0
        for k, ss in self.sup.items():
            if not any(set(s) <= set(on) for s in ss) and (v := self.t.any(on, np.array(k[:-3]), fields=self.lab[k][:1])) is not None:
                ss.add(v)
                new += 1
        return new

    def equations(self, on):
        return sum(len(self.lab[k]) for k, ss in self.sup.items() if any(set(s) <= set(on) for s in ss))

    def rank(self, on):
        return int(np.linalg.matrix_rank(self.ct.dq[[self.pos[i] for i in on]], 1e-8))

    def excess(self, on, seed=0):
        """Directions minus independent equations at a generic point with exactly ON switched on, every hidden generator included."""
        ct, rng = self.ct, np.random.default_rng(seed)
        neu = [int(j) for j in ct.neu]
        x = np.zeros(len(neu), complex)
        x[[self.pos[i] for i in on]] = rng.normal(size=len(on)) + 1j * rng.normal(size=len(on))
        g = ct.m.gauge[ct.neu].astype(float)
        q = [np.diag(v).astype(complex) for v in (g / np.abs(g).max()).T if np.abs(v).any()]
        v = np.array([e @ x for e in (*q, *(e for _, e in ct.gen))])
        off = np.ones(len(neu), bool)
        off[[self.pos[i] for i in on]] = False
        rk = lambda a: int(np.linalg.matrix_rank(a, tol=1e-7)) if a.size else 0  # noqa: E731
        inside_ = rk(v) - rk(v[:, off])                                      # generators that move the point within the set
        act = [neu.index(j) for k, ss in self.sup.items() if any(set(s) <= set(on) for s in ss) for j in self.lab[k]]
        return len(on) - inside_ - len(act) + rk(v[:, act]), {"directions": len(on) - inside_, "equations": len(act), "relations": rk(v[:, act])}

    def search(self, seconds, least=0):
        """Is there a set with at least LEAST more directions than equations?  ("no" | "yes" | "time", the set, its count, rounds)."""
        t0, n = time.time(), 0
        full = self.rank(range(len(self.zero)))
        if not hasattr(self.ct, "gen"):
            self.ct.gen = self.ct.generators()
        al = list(range(len(self.zero)))
        self.fill(al)
        if (e := self.excess(al))[0] >= least:
            return "yes", al, e, 0
        while time.time() - t0 < seconds:
            on, _, st = self.solve(max(5, seconds - time.time() + t0), full + least)
            n += 1
            if on is None:
                return ("no" if st == 2 else "time"), None, None, n
            if self.fill(on):
                continue
            if self.rank(on) < full:
                m = list(on)
                for i in range(len(self.zero)):
                    if i not in m and self.rank([*m, i]) < full:
                        m.append(i)
                self.cuts.append([i for i in range(len(self.zero)) if i not in m])
                continue
            e = self.excess(on)
            if e[0] >= least:
                return "yes", on, e, n
            self.wrong = getattr(self, "wrong", 0) + 1
            self.nogood.append(on)
        return "time", None, None, n


def kept(pair):
    """Contents and patterns that keep the light spectrum (R8621)."""
    return {r["key"]: json.loads(k[0]) for r in json.load(open(pair))["contents"] for k in r["pattern, verdict, light states beyond the MSSM by class (fields minus partners)"] if "kept" in k[1]}


def main(defs, cache, hidden, pair, out, tmp, seconds, keys=""):
    cs, ok = {r["key"]: r for r in map(json.loads, open(cache))}, kept(pair)
    for h in map(json.loads, open(hidden)):
        if h["key"] not in ok or keys and h["key"] not in keys.split(","):
            continue
        ct, seen = load(defs, h["key"], tmp), {}
        neu = [int(j) for j in ct.neu]
        for x in h["kept"]:
            if x["from K"] == ok[h["key"]] and x["D"] == "every charge broken" and x["mu from K"]:
                seen.setdefault(ct.canon([neu.index(j) for j in x["zero"]]), []).append(x)
        for i, xs in enumerate(sorted(seen.values(), key=lambda v: len(v[0]["class t"]) - v[0]["free"])):
            x, t0 = xs[0], time.time()
            b = Best(ct, cs[h["key"]], x, f"{tmp}/L_{h['key']}.pkl")
            res, on, e, n = b.search(float(seconds)) if float(seconds) else ("not searched", None, None, 0)
            if not float(seconds):
                ct.gen = ct.generators()
                b.fill(list(range(len(b.zero))))
            ex = b.excess(list(range(len(b.zero))))
            rec = {"key": h["key"], "from K": x["from K"], "orbit": i, "characters": len(xs), "class 0": len(b.zero), "class t": len(b.X), "all on: directions - equations": ex, "a set with directions >= equations": res, "its count": e, "rounds": n, "undecided labels": b.t.open, "sets below the programme's count": getattr(b, "wrong", 0),
                   "vevs": on and len(on), "x": x["x"], "on": on and [ct.m.c.name[b.zero[j]] for j in on]}
            print({k: v for k, v in rec.items() if k not in ("x", "on")}, f"{time.time() - t0:.0f} s", flush=True)
            with open(out, "a") as f:
                f.write(json.dumps(rec) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
