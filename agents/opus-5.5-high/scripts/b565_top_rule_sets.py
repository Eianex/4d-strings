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
Run: python FILE tables CLASSES.json CEILING.json DIR | python FILE run DIR OUT.jsonl SECONDS [CLASSES] | python FILE count DIR OUT.jsonl SECONDS CLASSES [DEG] [DRAWS] | python FILE pool DIR OUT.jsonl SECONDS CLASSES DRAWS | python FILE zero DIR OUT.jsonl SECONDS CLASS:DEG,...
"""

import glob
import json
import re
import sys
import time

import a2cubed_alist_flat as fl
import numpy as np
from b565_sets import Table, minimal, weight
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

BIG, LOW = 0.12, 1e-5


class Top(Table):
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

    def solve(self, stage, deg, seconds, one=False, cuts=(), rng=None):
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
        act = []
        if stage in ("S", "W0"):                                         # every term of W off, no equation with one term, count of the equations with some term on
            for b in minimal(frozenset(w) for w in self.w if len(w) <= deg):
                add([(i, 1) for i in b], 0, len(b) - 1)
            for e in fl.equations(d, deg).values():
                t = [term(b, True) for b in e.values()]
                if stage == "S":
                    act.append(nv)
                    nv += 1
                for x in set(t):
                    if stage == "S":
                        add([(act[-1], 1), (x, -1)], 0, np.inf)
                    if t.count(x) == 1:
                        add([(x, 1)] + [(y, -1) for y in set(t) if y != x], -np.inf, 0)
        # (a) Koenig group
        ro = {i: nv + k for k, i in enumerate(self.oh)}
        nv += len(ro)
        co = {j: nv + k for k, j in enumerate(self.ol)}
        nv += len(co)
        add([(ro[self.h33], 1)], 1, 1)
        add([(x, 1) for x in ro.values()] + [(x, -1) for x in co.values()], 1, np.inf)
        for (i, j), b in self.hd.items():
            for o in b:
                add([(x, 1) for x in o] + [(ro[i], 1), (co[j], -1)], -np.inf, len(o))
        # (b), (c)
        for size, sup in self.need.values():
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

    def whole(self, stage, deg, seconds, one=False, rng=None, cuts=None):
        """solve, with a cut for each U(1) left unbroken."""
        cuts, q, t0 = [] if cuts is None else cuts, self.d["Q"], time.time()
        while True:
            left = seconds - (time.time() - t0)
            if left < 1:
                return "time", None, None
            st, on, y = self.solve(stage, deg, left, one, cuts, rng)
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


def pool(folder, out, seconds, classes, draws):
    """More sets of stage F with random preferences: starts of the walk."""
    for c in classes.split(","):
        t, cuts, k = Top(f"{folder}/s{c}.pkl"), [], 0
        for s in range(1, int(draws) + 1):
            st, on, y = t.whole("F", 6, float(seconds), True, np.random.default_rng(s), cuts)
            if on is not None:
                k += 1
                with open(out, "a", encoding="utf8") as h:
                    h.write(json.dumps({"class": int(c), "draw": s, "on": on, "|v|^2": [float(f"{x:.6g}") for x in y[on]], "check": t.ranks(on), "W": t.strong(on, 6), "singles": t.singles(on, 6)}, default=lambda z: z.item() if hasattr(z, "item") else list(z)) + "\n")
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
    {"tables": tables, "run": run, "pool": pool, "zero": zero, "count": count}[sys.argv[1]](*sys.argv[2:])
