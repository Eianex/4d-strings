# ruff: noqa: E501
"""Can the cubic top keep a light H_u and a light Q with every extra pair massive? Integer programme for one class of parities (task b565-top-rule).

Unknown: which even neutral fields are on, their |v|^2. Generic coefficients, masses up to KM vevs. Stages, one inside the next:
 abc  (a) a group R of rows H_u with the one of the cubic top inside whose entries that are on meet at most |R| - 1 columns H_d (Koenig: the massless H_u has a
      component along the top one); the other rows keep rank n - 1 among themselves; (b) an entry Qb Q_j on, j not the Q of the cubic top; (c) perfect matchings for d, e (one pair eaten
      by the broken vector), the other L, W3 and octet;
 D    plus Cartan D = 0 with the Fayet-Iliopoulos term, |v|^2 <= 0.12, every U(1) broken (cuts);
 F    plus: no F equation, of a field on or off, with exactly one term on, W up to degree DEG.
S (start points and order of the classes, never used to drop one): D, no term of W with all its fields on, no equation with one term, and the least
      excess = (equations with some term on) - (fields on - rank): F = 0 on the set is generically possible to degree DEG if it is <= 0.
W0 D, no term of W with all its fields on, no F equation with one term. Where all terms of W up to degree DEG have a common weight (b565_weights.py: W -> aW), F = 0 forces W = 0
      there and, with generic coefficients, that every term is off: W0 is then necessary for F = 0 with W cut at DEG.
Nothing is asked about several components of one hidden multiplet in the first try of a proof: `one` = 1 allows at most one per multiplet (then all D vanish), tried first.
A class falls only on status 2 (infeasible, floating-point HiGHS) without `one`. Every set found is checked again with generic ranks.
Run: python FILE tables CLASSES.json CEILING.json DIR | python FILE run DIR OUT.jsonl SECONDS [CLASSES] | python FILE count DIR OUT.jsonl SECONDS CLASSES [DEG] [DRAWS] | python FILE pool DIR OUT.jsonl SECONDS CLASSES DRAWS [F or W0] [DEG] [ONE] | python FILE exact DIR OUT.jsonl SECONDS CLASS:DEG,... [KM] [DRAWS] [MODES: 1 one component, 0 any] [small] | python FILE relax DIR OUT.jsonl SECONDS CLASS:DEG,... | python FILE zero DIR OUT.jsonl SECONDS CLASS:DEG,...
"""

import glob
import json
import re
import sys
import time
from collections import Counter

import a2cubed_alist_flat as fl
import numpy as np
from b565_sets import Table, minimal, weight
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

BIG, LOW = 0.12, 1e-5


class Top(Table):
    small, skip = False, ()

    def __init__(self, path, km=6):
        super().__init__(path, km, 0)
        d = self.d
        (self.q64, self.u19, h), = [e for e in self.sup["yu"] if frozenset() in self.sup["yu"][e] and e[2] == d["cubic"][0]]
        self.oh = [j for j, z in enumerate(d["rows"]["L"]) if z == d["phase"]["Hu"]]
        self.ol = [j for j, z in enumerate(d["cols"]["L"]) if z == d["phase"]["Hd"]]
        self.h33 = self.oh[h]
        s = self.sup
        self.hd = {e: b for e, b in s["ML"].items() if e[0] in self.oh and e[1] in self.ol}
        e = {(a, b): x for (a, b), x in s["Me"].items()}
        for i, (up, dn) in enumerate(d["vec"]):
            for m, key in ((up, lambda a: ("g", a)), (dn, lambda a: (a, "g"))):  # noqa: B023
                for a in range(m.shape[0]):
                    z = [frozenset([int(j)]) for j in np.flatnonzero(m[a])]
                    if z:
                        e.setdefault((f"g{i}", a) if key(a)[0] == "g" else (a, f"g{i}"), []).extend(z)
        self.need = {"Md": (d["shape"]["Md"][0], s["Md"]), "Me": (d["shape"]["Me"][0] + len(d["vec"]), e), "H_u H_d": (len(self.oh) - 1, {k: b for k, b in self.hd.items() if k[0] != self.h33}),
                     "L": (len(d["rows"]["L"]) - len(self.oh), {k: b for k, b in s["ML"].items() if k[0] not in self.oh}),
                     "Q": (1, {k: b for k, b in s["MQ"].items() if k[1] != self.q64}), "W3": (1, s["MW3"]), "octet": (1, s["Moctet"])}

    def solve(self, stage, deg, seconds, one=False, cuts=(), rng=None, flats=()):
        d, n, s = self.d, self.n, np.abs(self.d["xi"]).max()
        r, c, v, lo, hi = [], [], [], [], []

        def add(t, a, b):
            for j, x in t:
                r.append(len(lo))
                c.append(j)
                v.append(x)
            lo.append(a)
            hi.append(b)
        nv, zz = 2 * n, {}
        if stage != "abc":
            for q, x in zip(d["Q"].T, d["xi"], strict=True):
                add([(n + i, float(z)) for i, z in enumerate(q) if abs(z) > 1e-12], x / s, x / s)
            for i in range(n):
                add([(n + i, 1), (i, -BIG / s)], -np.inf, 0)
                add([(n + i, 1), (i, -LOW / s)], 0, np.inf)
            for b in cuts:
                add([(i, 1) for i in b], 1, np.inf)
        if one:
            m = {}
            for i, key in enumerate(d["keys"]):
                m.setdefault(key[0], []).append(i)
            for z in m.values():
                if len(z) > 1:
                    add([(i, 1) for i in z], 0, 1)

        def term(o, both=False):
            nonlocal nv
            if len(o) == 1:
                return next(iter(o))
            if o not in zz:
                zz[o] = [nv, False]
                nv += 1
                for i in o:
                    add([(zz[o][0], 1), (i, -1)], -np.inf, 0)
            if both and not zz[o][1]:
                zz[o][1] = True
                add([(i, 1) for i in o] + [(zz[o][0], -1)], -np.inf, len(o) - 1)
            return zz[o][0]
        if stage == "F":
            for e in fl.equations(d, deg).values():
                t = [term(b, True) for b in e.values()]
                for x in set(t):
                    if t.count(x) == 1:
                        add([(x, 1)] + [(y, -1) for y in set(t) if y != x], -np.inf, 0)
        act, live = [], {}
        if flats:                                                        # at most dim(flat) equations with all their terms on in one coset of the flat
            es = {i: [frozenset(b) for b in e.values()] for i, e in fl.equations(d, deg).items()}
            for i in {i for f in flats for i in f[1]}:
                live[i] = nv
                nv += 1
                for x in {term(b, True) for b in es[i]}:
                    add([(live[i], 1), (x, -1)], 0, np.inf)
            for need, inside in flats:
                out = Counter()
                for i, new in inside.items():
                    out[live[i]] -= 1
                    for b in new:
                        out[term(b, True)] += 1
                add(list(out.items()), need - len(inside), np.inf)
        if stage in ("S", "W0"):                                         # every term of W off, no equation with one term, count of the equations with some term on
            for b in minimal(frozenset(w) for w in self.w if len(w) <= deg):
                add([(i, 1) for i in b], 0, len(b) - 1)
            for e in fl.equations(d, deg).values():
                t = [term(b, True) for b in e.values()]
                if self.small:                                           # |v| < 0.35: a term is not balanced by its own multiples with three more vevs
                    k = [Counter(b) for b in e]
                    for i, a in enumerate(k):
                        add([(t[i], 1)] + [(y, -1) for y in {y for q, y in zip(k, t, strict=True) if q != a and not (all(q[j] >= n1 for j, n1 in a.items()) and q.total() >= a.total() + 3)} - {t[i]}], -np.inf, 0)
                if stage == "S":
                    act.append(nv)
                    nv += 1
                for x in set(t):
                    if stage == "S":
                        add([(act[-1], 1), (x, -1)], 0, np.inf)
                    if t.count(x) == 1:
                        add([(x, 1)] + [(y, -1) for y in set(t) if y != x], -np.inf, 0)
        # (a) Koenig group
        ro = {} if "top H_u" in self.skip else {i: nv + k for k, i in enumerate(self.oh)}
        nv += len(ro)
        co = {} if "top H_u" in self.skip else {j: nv + k for k, j in enumerate(self.ol)}
        nv += len(co)
        if ro:
            add([(ro[self.h33], 1)], 1, 1)
            add([(x, 1) for x in ro.values()] + [(x, -1) for x in co.values()], 1, np.inf)
        for (i, j), b in self.hd.items() if ro else ():
            for o in b:
                add([(x, 1) for x in o] + [(ro[i], 1), (co[j], -1)], -np.inf, len(o))
        # (b), (c)
        for name, (size, sup) in self.need.items():
            if name in self.skip:
                continue
            line, xs = {}, []
            for e, b in sup.items():
                x = nv
                nv += 1
                xs.append(x)
                if frozenset() not in b:
                    add([(x, -1)] + [(y, 1) for y in {term(o) for o in b}], 0, np.inf)
                line.setdefault(("r", e[0]), []).append(x)
                line.setdefault(("c", e[1]), []).append(x)
            for q in line.values():
                add([(x, 1) for x in q], 0, 1)
            add([(x, 1) for x in xs], size, np.inf)
        a = coo_matrix((v, (r, c)), shape=(len(lo), nv)).tocsr()
        w = np.zeros(nv)
        if rng is not None:
            w[:n] = rng.normal(size=n)
        if stage == "S":
            w[:n] -= 1
            w[act] = 1
        up = np.r_[np.ones(n), np.full(n, BIG / s), np.ones(nv - 2 * n)]
        whole = np.r_[np.ones(n), np.zeros(nv - n)]
        whole[[*ro.values(), *co.values()]] = 1
        o = milp(w, integrality=whole, bounds=Bounds(np.zeros(nv), up), constraints=LinearConstraint(a, lo, hi), options={"time_limit": seconds, "mip_rel_gap": 0.02 if stage == "S" else 0.5})
        if o.x is None:
            return {2: "infeasible", 1: "time"}.get(o.status, str(o.message)), None, None
        return "set", [i for i in range(n) if o.x[i] > 0.5], np.maximum(o.x[n:2 * n], 0) * s

    def flat(self, on, deg, rng):
        """[] if the equations F = 0 with the fields `on` have solutions with all of them non-zero for generic coefficients: by Bernstein (and Rado) every group of k equations
        must have exponents that span at least k directions. If not, [(fixes needed, {equation: supports outside the span})] for the group of a dependent set."""
        s, n = set(on), self.n
        if not hasattr(self, "_eq") or self._eq[0] != deg:
            self._eq = deg, {i: list(e) for i, e in fl.equations(self.d, deg).items()}
        vec = lambda b: np.bincount(b, minlength=n)  # noqa: E731
        act = {i: a for i, e in self._eq[1].items() if (a := [b for b in e if set(b) <= s])}
        dif = {i: np.array([vec(b) for b in a[1:]]).reshape(-1, n) - vec(a[0]) for i, a in act.items()}
        names = list(act)
        r = np.array([rng.normal(size=len(dif[i])) @ dif[i] if len(dif[i]) else np.zeros(n) for i in names]).reshape(-1, n)
        u, z, _ = np.linalg.svd(r)
        k = int((z > 1e-7).sum())
        if k == len(names):
            return []
        out = []
        for c in u[:, k:].T:                                             # the equations of one dependence, made smaller greedily
            grp = [i for i, x in zip(names, c, strict=True) if abs(x) > 1e-7]
            for i in list(grp):
                m = [names.index(j) for j in grp if j != i]
                if m and np.linalg.matrix_rank(r[m], 1e-7) < len(m):
                    grp.remove(i)
            b = np.vstack([dif[i] for i in grp])
            u2, z2, v2 = np.linalg.svd(b)
            base = v2[: int((z2 > 1e-7).sum())]
            far = lambda x: np.abs(x - (x @ base.T) @ base).max() > 1e-6  # noqa: B023, E731
            inside = {i: [frozenset(b) for b in self._eq[1][i] if far(vec(b) - vec(a[0]))] for i, a in act.items() if not any(far(x) for x in dif[i])}
            f = len(inside) - len(base), inside
            if f[0] > 0 and not any(f[1].keys() == g[1].keys() for g in out):
                out.append(f)
        return out

    def exact(self, deg, seconds, one=True, rng=None, show=False):
        """Stage W0 and the condition of Bernstein: (result, on, |v|^2, rounds)."""
        t0, flats, cuts, g = time.time(), [], [], np.random.default_rng(1)
        while (left := seconds - (time.time() - t0)) > 1:
            st, on, y = self.whole("W0", deg, left, one, rng, cuts, flats)
            if on is None:
                return st, None, None, len(flats)
            new = self.flat(on, deg, g)
            if show:
                print("    round", len(flats), round(time.time() - t0), "s, on", len(on), "fixes", [f[0] for f in new], flush=True)
            if not new:
                return st, on, y, len(flats)
            flats += new
        return "time", None, None, len(flats)

    def whole(self, stage, deg, seconds, one=False, rng=None, cuts=None, flats=()):
        """solve, with a cut for each U(1) left unbroken."""
        cuts, q, t0 = [] if cuts is None else cuts, self.d["Q"], time.time()
        while True:
            left = seconds - (time.time() - t0)
            if left < 1:
                return "time", None, None
            st, on, y = self.solve(stage, deg, left, one, cuts, rng, flats)
            if on is None or stage == "abc":
                return st, on, y
            u, z, _ = np.linalg.svd(q[on].T)
            k = q.shape[1] - int((z > 1e-7).sum())
            if not k:
                return st, on, y
            cuts.append([i for i in range(self.n) if np.abs(q[i] @ u[:, -k:]).max() > 1e-7])

    def ranks(self, on, seed=0):
        """Generic ranks with the fields `on`: what is massless, weight of the top fields in the light H_u and Q (random coefficients, |v| of the order of the set is not used)."""
        g, s = np.random.default_rng(seed), set(on)
        out = {}
        mat = {}
        for t, (size, sup) in [*self.need.items(), ("all", (len(self.oh) - 1, self.hd))]:
            rows, cols = sorted({str(e[0]) for e in sup}), sorted({str(e[1]) for e in sup})
            m = np.zeros((max(len(rows), 1), max(len(cols), 1)), complex)
            for e, b in sup.items():
                k = sum(o <= s for o in b)
                if k:
                    m[rows.index(str(e[0])), cols.index(str(e[1]))] = (g.normal(size=k) + 1j * g.normal(size=k)).sum()
            mat[t] = m, rows, cols
            out[t] = size - int(np.linalg.matrix_rank(m, 1e-9))
        m, rows, _ = mat["all"]
        u, z, _ = np.linalg.svd(m)
        k = str(self.h33)
        zero = u[:, int((z > 1e-9).sum()):]
        out["weight of the top H_u"] = 1.0 if k not in rows else round(float((np.abs(zero[rows.index(k)]) ** 2).sum()), 3)
        out["Q of the top has a mass term"] = any(o <= s for o in self.sup["MQ"].get((0, self.q64), []))
        return out


def orders(t):
    """Least number of vevs of Qb Q_top, Qb Q_other, and of the row of the top H_u."""
    s = t.sup
    low = lambda b: min((len(o) for o in b), default=99)  # noqa: E731
    return {"Qb Q top": low(s["MQ"].get((0, t.q64), [])), "Qb Q other": sorted(low(b) for e, b in s["MQ"].items() if e[1] != t.q64), "mu row": sorted(low(b) for e, b in t.hd.items() if e[0] == t.h33)}


def tables(classes, ceiling, folder):
    import b565_walk as bw
    for i, z in enumerate(json.load(open(ceiling, encoding="utf8"))):
        if not z["fallen"]:
            bw.table(classes, i, f"{folder}/s{i}.pkl", 6, 6, 0, 0, 1)


def run(folder, out, seconds, only=""):
    files = sorted(glob.glob(f"{folder}/s*.pkl"), key=lambda f: int(re.findall(r"s(\d+)\.pkl", f)[0]))
    for f in files:
        c = int(re.findall(r"s(\d+)\.pkl", f)[0])
        if only and str(c) not in only.split(","):
            continue
        t = Top(f)
        r = {"class": c, "fields": t.n, "least vevs": orders(t)}
        for stage in ("abc", "D", "F"):
            for one in (True, False):
                t0 = time.time()
                st, on, y = t.whole(stage, 6, float(seconds), one)
                r[stage] = {"result": st, "one component": one, "seconds": round(time.time() - t0)}
                if on is not None:
                    r[stage] |= {"on": on, "check": t.ranks(on), "singles": t.singles(on, 6), "W": t.strong(on, 6)}
                    if stage != "abc":
                        r[stage]["|v|^2"] = [float(f"{x:.6g}") for x in y[on]]
                    break
            if r[stage]["result"] == "infeasible":
                break
        print(c, r["least vevs"], {k: {a: b for a, b in v.items() if a not in ("on", "|v|^2")} for k, v in r.items() if k in ("abc", "D", "F")}, flush=True)
        with open(out, "a", encoding="utf8") as h:
            h.write(json.dumps(r, separators=(",", ":"), default=lambda z: z.item() if hasattr(z, "item") else list(z)) + "\n")


def relax(folder, out, seconds, spec):
    """Which demand is in the way: stage W0 with the condition of Bernstein, small vevs, one component, with one demand left out at a time; and W0 with one demand alone."""
    names = ["top H_u", "Q", "Md", "Me", "H_u H_d", "L", "W3", "octet"]
    for c, deg in (map(int, z.split(":")) for z in spec.split(",")):
        t = Top(f"{folder}/s{c}.pkl", 6)
        t.small, r = True, {"class": c, "degree": deg}
        for what, sk in [("nothing", names), *((f"only {n}", [m for m in names if m != n]) for n in names), *((f"without {n}", [n]) for n in names), ("without W3, octet", ["W3", "octet"])]:
            t.skip = sk
            r[what] = t.exact(deg, float(seconds), True)[0]
        print(r, flush=True)
        with open(out, "a", encoding="utf8") as h:
            h.write(json.dumps(r) + "\n")


def zero(folder, out, seconds, spec, km=6):
    """Stage W0 for CLASS:DEG,...: first with one component per multiplet (a set is a set), then without (infeasible is the bound)."""
    for c, deg in (map(int, z.split(":")) for z in spec.split(",")):
        t = Top(f"{folder}/s{c}.pkl", int(km))
        r = {"class": c, "degree": deg, "masses up to": int(km), "common weight": weight([[*np.bincount(w, minlength=t.n).tolist(), 1] for w in t.w if len(w) <= deg], t.n)}
        for one in (True, False):
            t0 = time.time()
            st, on, y = t.whole("W0", deg, float(seconds), one)
            r["one component" if one else "any"] = [st, round(time.time() - t0)]
            if on is not None:
                r |= {"on": on, "|v|^2": [float(f"{x:.6g}") for x in y[on]], "check": t.ranks(on), "equations with one term, with any": t.singles(on, deg)}
                break
        print({k: v for k, v in r.items() if k not in ("on", "|v|^2")}, flush=True)
        with open(out, "a", encoding="utf8") as h:
            h.write(json.dumps(r, separators=(",", ":"), default=lambda z: z.item() if hasattr(z, "item") else list(z)) + "\n")


def exact(folder, out, seconds, spec, km=6, draws=1, modes="10", small=""):
    """Stage W0 with the condition of Bernstein, CLASS:DEG,... as `zero`."""
    for c, deg in (map(int, z.split(":")) for z in spec.split(",")):
        t = Top(f"{folder}/s{c}.pkl", int(km))
        t.small = bool(small)
        for one in (z == "1" for z in modes):
            for s in range(int(draws)):
                t0 = time.time()
                st, on, y, k = t.exact(deg, float(seconds), one, np.random.default_rng(s) if s else None)
                r = {"class": c, "degree": deg, "masses up to": int(km), "one component": one, "small vevs": t.small, "result": st, "cuts": k, "seconds": round(time.time() - t0), "draw": s}
                if on is not None:
                    r |= {"on": on, "|v|^2": [float(f"{x:.6g}") for x in y[on]], "check": t.ranks(on), "singles": t.singles(on, deg), "free": len(on) - t.d["Q"].shape[1]}
                print({k: v for k, v in r.items() if k not in ("on", "|v|^2")}, flush=True)
                with open(out, "a", encoding="utf8") as h:
                    h.write(json.dumps(r, separators=(",", ":"), default=lambda z: z.item() if hasattr(z, "item") else list(z)) + "\n")
                if on is None:
                    break
            if on is not None:
                break


def pool(folder, out, seconds, classes, draws, stage="F", deg=6, one=1):
    """More sets of stage F (or W0) with random preferences: starts of the walk."""
    for c in classes.split(","):
        t, cuts, k = Top(f"{folder}/s{c}.pkl"), [], 0
        for s in range(1, int(draws) + 1):
            st, on, y = t.whole(stage, int(deg), float(seconds), bool(int(one)), np.random.default_rng(s), cuts)
            if on is not None:
                k += 1
                with open(out, "a", encoding="utf8") as h:
                    h.write(json.dumps({"class": int(c), "draw": s, "on": on, "|v|^2": [float(f"{x:.6g}") for x in y[on]], "check": t.ranks(on), "W": t.strong(on, 6), "singles": t.singles(on, int(deg)), "free": len(on) - t.d["Q"].shape[1]}, default=lambda z: z.item() if hasattr(z, "item") else list(z)) + "\n")
        print(c, "sets", k, "of", draws, flush=True)


def count(folder, out, seconds, classes, deg=6, draws=1):
    for c in classes.split(","):
        t, cuts = Top(f"{folder}/s{c}.pkl"), []
        for s in range(int(draws)):
            t0 = time.time()
            st, on, y = t.whole("S", int(deg), float(seconds), True, None if s == 0 else np.random.default_rng(s), cuts)
            r = {"class": int(c), "stage": "S", "degree": int(deg), "draw": s, "result": st, "seconds": round(time.time() - t0)}
            if on is not None:
                eq = {g: t.singles(on, g) for g in (6, 7, 8) if g <= t.d["kw"]}
                r |= {"on": on, "|v|^2": [float(f"{x:.6g}") for x in y[on]], "free": len(on) - t.d["Q"].shape[1], "equations with one term, with any": eq, "W": t.strong(on, 8), "check": t.ranks(on)}
            print({k: v for k, v in r.items() if k not in ("on", "|v|^2")}, flush=True)
            with open(out, "a", encoding="utf8") as h:
                h.write(json.dumps(r, separators=(",", ":"), default=lambda z: z.item() if hasattr(z, "item") else list(z)) + "\n")
            if on is None:
                break


if __name__ == "__main__":
    {"tables": tables, "run": run, "pool": pool, "zero": zero, "relax": relax, "exact": exact, "count": count}[sys.argv[1]](*sys.argv[2:])
