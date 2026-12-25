# ruff: noqa: E501
"""Which hidden groups can condense in the contents of class (a) and (b) of a2cubed, and at which order in the vevs (task hidden-condense, points 1 and 2).

For every product H of simple subgroups of the hidden group (a2cubed_dilaton_hidden.subgroups: regular, principal, diagonal) and every character chi of the wanted kind with the light cubic top:
 commute  chi may act on H only as an element of H: equal phases on the underlying roots of one simple root of H; it is divided by that element, so on doublets it can have order 4;
 massive  the matter charged under H is vector-like under SM x H x chi, and pseudo-real representations come in even number for each self-conjugate chi;
 vevs     singlets of H (a multiplet counts only if it contains one), chi-invariant, neutral under the Standard Model;
 D = 0    sum |v|^2 q = -t with |v|^2 >= 0. `no` of the linear programme is a proof up to its tolerance. `proof`: a solution with one singlet per multiplet (no root generator connects two vevs)
          with every U(1) broken and with no root left besides SM x H, hypercharged ones included.
 orders   all allowed vevs on: lowest number of vevs (<= 6) of every mass of the matter of H, all selection rules; cheapest complete pairing. No vacuum with the same H and chi can do better.
          K = [sum over pairs 2 T dim k - sum over eaten pairs 2 (2 T dim)] / C, so that W = C0 eps^K exp(-2 pi k x / C) M_P^3.
Run: PYTHONPATH=LIB:scripts python FILE degree DATA SCAN.jsonl OUT.jsonl DMAX [KEYS]
     ... python FILE scan DATA OUT.jsonl KIND KEYS     KIND: protect (Z3 in class (a), parity in (b)), parity, none; DATA holds a2cubed_wide.json with the models wanted.
"""

import json
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_dilaton_hidden as hd
import a2cubed_filters_all as al
import a2cubed_filters_second as se
import networkx as nx
import numpy as np
import protected_two_all_on as po
from scipy.optimize import linprog

CAS = {"A1": 2, "A2": 3, "A3": 4, "C2": 3}
MOST = 12                                                                # sets of vevs of one H whose orders are computed


def bar(t):
    return (t[1], t[0], t[2], -t[3])


def sm_dim(t):
    p, q, w, _ = t
    return (p + 1) * (q + 1) * (p + q + 2) // 2 * (w + 1)


class Content:
    def __init__(self, key):
        c, _ = se.case(key)
        self.c, self.f, self.key = c, c.m.f, key
        lat, self.lat = self.f.lat, self.f.lat
        r = self.f.roots.astype(float)
        self.roots = self.f.roots.astype(int)
        gen = np.vstack([self.f.sm / cm.U, self.f.y])
        self.neutral_roots = self.roots[np.abs(lat.ip(r / cm.U, gen)).max(1) < 1e-6]
        self.comp = hd.simple_system(lat, self.neutral_roots)
        self.kinds = [k for k, _ in self.comp]
        self.level = [round(2 * cm.U**2 / float(lat.ip(s[0].astype(float), s[0].astype(float)))) for _, s in self.comp]
        self.ids = list(c.top.values())                                   # one component per hidden weight
        self.k = list(c.top)                                              # (multiplet, hidden weight)
        q = c.q[self.ids].astype(float)
        self.lab = [hd.labels(lat, q, s) for _, s in self.comp]
        sm = c.m.sm if np.array_equal(c.y, c.m.sm[:, 3]) else np.c_[c.m.sm[:, 1], c.m.sm[:, 0], c.m.sm[:, 2], -c.m.sm[:, 3]]
        self.type = [tuple(int(v) for v in sm[i]) for i in self.ids]
        # coordinates of the roots in the basis of c.co
        base = np.linalg.lstsq(c.co.astype(float), c.q.astype(float), rcond=None)[0]
        self.rco = np.linalg.lstsq(base.T, r.T, rcond=None)[0].T
        assert np.abs(self.rco - np.round(self.rco)).max() < 1e-6
        self.rco = np.round(self.rco).astype(int)
        self.rat = {tuple(x): i for i, x in enumerate(self.roots.tolist())}
        self.co = c.co[self.ids]
        self.a, self.t = c.a[self.ids], c.t
        self.study = None

    # ------------------------------------------------------------ characters
    def characters(self, kind):
        """[(name, p, chi)] of the wanted kind with the cubic top on light phases."""
        al.rt.rf.FULL, al.rt.rf.EVEN, al.rt.rf.ODD = al.rt.rf.sums()       # orders() enlarges these tables
        if kind == "none":
            return [("none", 1, np.zeros(self.co.shape[1], int))]
        c = self.c
        st = al.rt.Study(self.f)
        y = al.fl.yukawas(st)
        y["down"] = [[list(a) for a in k] for k in st.triples(st.Q, st.comps((1, 0, 0, 2)), st.comps((0, 0, 1, -3)))]
        out = []
        for p in ((3,) if kind == "Z3" else (2,)):
            for chi, h, el in al.characters(c, p):
                name = al.TYPE.get((p, h, el))
                if not name:
                    continue
                v, _ = al.even(c, chi, p)
                if not al.tops(c, y, v, p, h, el)[0]:
                    continue
                if p == 3 and name == "B+L-2Y":
                    z = Counter(int(v[i]) for _, i in c.neutral)
                    if z[el] - z[-el % 3] <= 0:
                        continue
                out.append((name, p, np.array(chi)))
        return out

    # ------------------------------------------------------------ one H
    def group(self, h):
        """Labels under H, underlying simple roots of each simple root of H, multiplet blocks with their irreps."""
        lab = np.hstack([sum(self.lab[i] @ np.array(m).T for i, m in e) for _, _, e in h])
        under = []
        for _, _, e in h:
            n = len(e[0][1])
            under += [[self.comp[i][1][j] for i, m in e for j in np.flatnonzero(np.array(m)[a])] for a in range(n)]
        span = np.array([r for u in under for r in u], float)
        g = self.lat.gram
        proj = np.eye(22) - g @ span.T @ np.linalg.solve(span @ g @ span.T, span)
        perp = np.round(self.c.q[self.ids].astype(float) @ proj, 3) + 0.0
        blocks = defaultdict(list)
        for n, (i, _) in enumerate(self.k):
            blocks[(i, tuple(perp[n].tolist()))].append(n)
        kinds = [k for k, _, _ in h]
        rank = lab.shape[1]
        irr, vev = [], []
        for (i, _), ns in blocks.items():
            d = hd.decompose(kinds, Counter(tuple(lab[n].tolist()) for n in ns))
            for top, c in d.items():
                if any(top):
                    irr.append((top, self.type[ns[0]], i, ns, c))
            s = d.get((0,) * rank, 0)
            if s and self.type[ns[0]] == (0, 0, 0, 0):
                z = [n for n in ns if not lab[n].any()]
                vev.append({"mult": i, "at": z, "a": self.a[z].mean(0), "bound": len(ns) > 1})
        return {"lab": lab, "under": under, "kinds": kinds, "irr": irr, "vev": vev, "span": span, "regular": all(len(u) == 1 for u in under), "nr": sum(self.positive(h)) * 2}

    @staticmethod
    def positive(h):
        return [{"A1": 1, "A2": 3, "A3": 6, "C2": 4}[k] for k, _, _ in h]

    def phase(self, h, g, p, chi):
        """chi divided by the element of H that acts like it on the roots of H, in 1/(12 p) of a turn; None if chi mixes H with something else."""
        v = 12 * (self.co @ chi)
        x = []
        for u in g["under"]:
            s = {int(self.rco[self.rat[tuple(r.tolist())]] @ chi) % p for r in u}
            if len(s) > 1:
                return None
            x.append(s.pop())
        if any(x):
            at = 0
            for k, _, _ in h:
                inv = np.linalg.inv(np.array(hd.CARTAN[k], float))
                n = len(inv)
                w = np.round(12 * inv.T @ np.array(x[at:at + n])).astype(int) if k != "C2" else np.round(12 * np.array(x[at:at + n]) @ inv.T).astype(int)
                v = v - g["lab"][:, at:at + n] @ w
                at += n
        return v % (12 * p)

    @staticmethod
    def conj(kinds, top):
        out, at = [], 0
        for k in kinds:
            n = len(hd.CARTAN[k])
            z = top[at:at + n]
            out += z[::-1] if k in ("A2", "A3") else z
            at += n
        return tuple(out)

    @staticmethod
    def pseudo(kinds, top, t):
        s, at = t[2], 0
        for k in kinds:
            n = len(hd.CARTAN[k])
            s += top[at] if k in ("A1", "C2") else 0
            at += n
        return s % 2 == 1

    def massive(self, g, v, n12):
        """Is the matter of H vector-like under SM x H x phase? v: phases of the components in 1/n12."""
        net = Counter()
        for top, t, _, ns, c in g["irr"]:
            hi = [n for n in ns if tuple(g["lab"][n].tolist()) == top]
            for x in Counter(int(v[n]) for n in hi).items() if len(hi) == c else [(int(v[hi[0]]), c)]:
                net[top, t, x[0]] += x[1]
        for (top, t, x), c in net.items():
            b = (self.conj(g["kinds"], top), bar(t), -x % n12)
            if net.get(b, 0) != c or (b == (top, t, x) and self.pseudo(g["kinds"], top, t) and c % 2):
                return False
        return True

    def flat(self, g, on, under_ranks, tries=30):
        """(state, vevs of the solution). State: 'no D = 0', 'n U(1) left', 'roots left', 'Cartan' (only the necessary part), 'proof'."""
        if not on:
            return "no D = 0", []
        a = np.array([g["vev"][i]["a"] for i in on])
        need = self.c.rk - 4 - under_ranks

        def solve(sel):
            m, n = a[sel].T, len(sel)
            z = linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[m, m, self.t[:, None]], b_eq=np.zeros(len(m)), bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
            if z.status:
                return None
            return [s for s, x in zip(sel, z.x[:n], strict=True) if x > 1e-6]
        p = solve(list(range(len(on))))
        if p is None:
            return "no D = 0", []
        u = need - int(np.linalg.matrix_rank(a[p], 1e-8))
        if u:
            return f"{u} U(1) left", []

        def closed(p):
            dead = np.abs(self.c.rootsf @ a[p].T).max(1) < 1e-6
            r = self.roots[dead].astype(float) / cm.U
            smr = np.abs(self.lat.ip(r, self.f.sm / cm.U)).max(1) > 1e-6
            und = {tuple(x) for x in self.under_roots(g)}
            ok = smr.sum() == 8 and all(tuple(x) in und for x in self.roots[dead][~smr].tolist())
            if not g["regular"]:                                      # the off-diagonal generators need a bound singlet
                ok &= any(g["vev"][on[s]]["bound"] for s in p)
            return ok
        if not closed(p):
            return "roots left", []
        rng = np.random.default_rng(0)
        by = defaultdict(list)
        for s, i in enumerate(on):
            by[g["vev"][i]["mult"]].append(s)
        for _ in range(tries if any(len(x) > 1 for x in by.values()) else 1):
            q = solve([int(rng.choice(x)) for x in by.values()])
            if q and need == int(np.linalg.matrix_rank(a[q], 1e-8)) and closed(q):
                return "proof", [on[s] for s in q]
        return "Cartan", [on[s] for s in p]

    def under_roots(self, g):
        """All roots in the span of the underlying simple roots that belong to the algebra they generate."""
        s = [tuple(r.astype(int).tolist()) for u in g["under"] for r in u]
        have, new = set(s), list(s)
        while new:
            r = new.pop()
            for x in s:
                y = tuple(a + b for a, b in zip(r, x, strict=True))
                if y in self.rat and y not in have:
                    have.add(y)
                    new.append(y)
        return have | {tuple(-a for a in r) for r in have}

    # ------------------------------------------------------------ orders
    def orders(self, h, g, v, n12, on, kmax=6):
        """Orders of the masses of the matter of H, K of every factor and what stays without mass."""
        f = self.f
        if self.study is None:
            self.study = al.rt.Study(f)
        st = self.study
        al.rt.rf.FULL, al.rt.rf.EVEN, al.rt.rf.ODD = al.rt.rf.sums()
        at = [n for i in on for n in g["vev"][i]["at"]]
        st.set_vevs([self.k[n] for n in at])
        st.tables()
        po.deeper(st, kmax)
        lab, field = g["lab"], []
        for top, t, i, ns, c in g["irr"]:
            hi = [n for n in ns if tuple(lab[n].tolist()) == top][:c]
            lo = [n for n in ns if tuple(lab[n].tolist()) == tuple(-x for x in self.conj(g["kinds"], top))][:c]
            field += [(top, t, i, a, b, int(v[a])) for a, b in zip(hi, lo, strict=True)]
        eat, rl = Counter(), self.roots.astype(float)
        rlab = np.hstack([sum(hd.labels(self.lat, rl, self.comp[i][1]) @ np.array(m).T for i, m in e) for _, _, e in h])
        und = self.under_roots(g)
        s6 = np.array([2 * self.lat.ip(rl, x / cm.U) / self.lat.ip(x / cm.U, x / cm.U) / cm.U for x in self.f.sm]).T
        y6 = 6 * self.lat.ip(rl / cm.U, self.f.y)
        tab = Counter()
        for n, r in enumerate(self.roots.tolist()):
            if (rlab[n].any() or not g["regular"]) and tuple(r) not in und and not s6[n].any():
                tab[(*rlab[n].tolist(), 0, 0, 0, round(float(y6[n])))] += 1
        if not g["regular"]:                                          # broken generators of the underlying factors: adjoint of each minus that of H
            for r in und:
                n = self.rat[r]
                tab[(*rlab[n].tolist(), 0, 0, 0, 0)] += 1
            for e, k in zip(h, self.positive(h), strict=True):
                del e, k
        nr = len(g["kinds"])
        size = rlab.shape[1]
        if g["regular"]:
            for top, c in hd.decompose(g["kinds"], {k: x for k, x in tab.items() if any(k[:size])}).items():
                eat[top[:size], tuple(top[size:])] += c
        out = {"fields": len(field), "vevs on": len(at)}
        per, total, miss, broken = {}, [Fr(0)] * nr, [], []
        cuts = np.cumsum([0] + [len(hd.CARTAN[k]) for k in g["kinds"]])

        def tt(top, t):
            """2 T dim of the representation for each factor of H."""
            dims = [sum(hd.weights(k, tuple(top[a:b])).values()) for k, a, b in zip(g["kinds"], cuts, cuts[1:], strict=False)]
            z = []
            for j, (k, a, b) in enumerate(zip(g["kinds"], cuts, cuts[1:], strict=False)):
                rest = np.prod([d for i, d in enumerate(dims) if i != j], dtype=int) * sm_dim(t)
                z.append(2 * hd.index_t(k, top[a:b]) * int(rest))
            return z
        seen = set()
        for top, t in sorted({(x[0], x[1]) for x in field}):
            b = (self.conj(g["kinds"], top), bar(t))
            if (top, t) in seen:
                continue
            seen |= {(top, t), b}
            A, B = [x for x in field if x[:2] == (top, t)], [x for x in field if x[:2] == b]
            own = b == (top, t)
            e = eat[top, t] if own else min(eat[top, t], eat[b])
            G = nx.Graph()
            G.add_nodes_from(("r", i) for i in range(len(A)))
            if not own:
                G.add_nodes_from(("c", i) for i in range(len(B)))
            for i, x in enumerate(A):
                for j, y in enumerate(B):
                    if own and (j < i or (j == i and self.pseudo(g["kinds"], top, t))) or (x[5] + y[5]) % n12:
                        continue
                    k = self.entry(st, x, y, kmax)
                    if k is not None:
                        if own and i == j:                            # a real field with its own mass: half a pair
                            G.add_edge(("r", i), ("self", i), weight=2 * k)
                            G.add_edge(("self", i), ("void", i), weight=0)
                        else:
                            G.add_edge(("r", i), ("r" if own else "c", j), weight=4 * k)
            for u in range((1 if own else 2) * e if own else e):      # eaten: free partners
                for n in list(G):
                    if n[0] in ("r", "c") and (own or n[0] == "r"):
                        G.add_edge(n, ("eat", u), weight=0)
                if not own:
                    for n in list(G):
                        if n[0] == "c":
                            G.add_edge(n, ("eat2", u), weight=0)
            G.add_edges_from((a, c, {"weight": w["weight"]}) for a, c, w in list(G.edges(data=True)))
            real = [n for n in G if n[0] in ("r", "c")]
            H = nx.Graph()
            H.add_nodes_from(G)
            for a, c, w in G.edges(data=True):                        # first cover the fields, then the cost
                s = (a[0] in ("r", "c")) + (c[0] in ("r", "c"))
                H.add_edge(a, c, weight=10000 * s - w["weight"])
            M = nx.max_weight_matching(H)
            cov = {n for z in M for n in z if n[0] in ("r", "c")}
            cost = sum(G[a][c]["weight"] for a, c in M)
            ks = sorted([G[a][c]["weight"] // 4 for a, c in M if a[0] in ("r", "c") and c[0] in ("r", "c")])
            left = len(real) - len(cov)
            z = tt(top, t)
            for j in range(nr):
                total[j] += Fr(cost, 4) * z[j] - (2 * e * z[j] if not own else Fr(e, 1) * z[j])
            per[str((*top, "|", *t))] = {"fields": [len(A), len(B)], "orders": ks, "eaten": e, "without mass": left}
            if left:
                miss.append([list(top), list(t), left])
        out |= {"matter": per, "K": [str(x / CAS[k]) for x, k in zip(total, g["kinds"], strict=True)], "without mass up to order 6": miss, "not counted: broken vectors": not g["regular"]}
        bb = []
        for j, k in enumerate(g["kinds"]):
            light = sum(Fr(tt(top, t)[j], 2) * n for top, t, n in miss)
            bb.append(str(3 * CAS[k] - light))
        out["b after the masses"] = bb
        del broken
        return out

    def entry(self, st, x, y, kmax):
        """Lowest order of the mass of highest component x with lowest component y, or None."""
        f, (ia, ha), (ib, hb) = self.f, self.k[x[3]], self.k[y[4]]
        qa, qb = f.mult[ia]["high"][ha], f.mult[ib]["low"][hb]
        for k in range(kmax + 1):
            for m in st.monomials((ia, ib), -(qa + qb), k, k):
                ids = (ia, ib, *(st.v[n][0] for n in m))
                if not f.rule_n(ids, [qa, qb, *(st.vq[n] for n in m)]):
                    continue
                o = sorted(range(len(ids)), key=lambda n: ids[n])
                cc = (ha, hb, *(st.v[n][1] for n in m))
                if st.ten(tuple(ids[n] for n in o), tuple(cc[n] for n in o)):
                    return k
        return None


    def visible(self, st, g, v, n12, kmax=6):
        """{type: [pairs wanted, pairs with a mass of at most kmax vevs]} of the extra pairs neutral under H, with the vevs of st (generic rank; the lightest doublet pair is the Higgs)."""
        out, by = {}, defaultdict(list)
        for n, t in enumerate(self.type):
            if any(t) and not g["lab"][n].any():
                by[t].append((None, t, None, n, n, int(v[n])))
        for t, A in sorted(by.items()):
            b = bar(t)
            if b not in by or (b != t and b in out) or (b != t and t not in al.rt.NAME and t < b) or (b in al.rt.NAME and t not in al.rt.NAME):
                continue
            B = by[b]
            ok = {(i, j) for i, x in enumerate(A) for j, y in enumerate(B) if not (x[5] + y[5]) % n12 and self.entry(st, x, y, kmax) is not None}
            want = min(len(A), len(B)) - (t == (0, 0, 1, -3)) - st.eaten[t]
            out[t] = [want, min(want, po.ps.rank(range(len(A)), range(len(B)), lambda i, j, ok=ok: (i, j) in ok))]
        return {al.rt.name(t): x for t, x in out.items()}


def show(h):
    return " x ".join(f"{k}_{lv}" + ("" if len(e) == 1 else "diag") for k, lv, e in h)


def scan(data, out, kind, keys):
    se.DATA = Path(data)
    for key in keys.split(","):
        t0 = time.time()
        m = Content(key)
        kd = kind.get(key) if isinstance(kind, dict) else kind
        cs = m.characters(kd)
        res = {"key": key, "kind": kd, "characters with the light top": len(cs), "hidden": [f"{k}_{lv}" for k, lv in zip(m.kinds, m.level, strict=True)], "H": []}
        for h in hd.subgroups(m.kinds, m.level):
            if not h:
                continue
            g = m.group(h)
            if not g["regular"] and not any(z["bound"] for z in g["vev"]):
                continue                                               # no vev breaks the underlying factors down to H
            if not m.massive(g, np.zeros(len(m.ids), int), 1):
                continue
            rk = int(np.linalg.matrix_rank(g["span"]))
            st, best = Counter(), []
            for name, p, chi in cs:
                v = m.phase(h, g, p, chi)
                if v is None:
                    st["chi mixes H"] += 1
                    continue
                if not m.massive(g, v, 12 * p):
                    st["matter left by chi"] += 1
                    continue
                on = [i for i, z in enumerate(g["vev"]) if not v[z["at"]].any()]
                s, sol = m.flat(g, on, rk)
                st[s] += 1
                if s in ("proof", "Cartan"):
                    best.append((s, len(on), name, p, chi, v, on, sol))
            row = {"H": [[k, lv, [[i, np.array(x).tolist()] for i, x in e]] for k, lv, e in h], "name": show(h), "regular": g["regular"], "result": dict(st), "orders": []}
            sig = {}
            for b in sorted(best, key=lambda b: (b[0] != "proof", -b[1])):
                sig.setdefault(tuple(sorted(b[6])), b)
            for b in list(sig.values())[:MOST]:
                o = m.orders(h, g, b[5], 12 * b[3], b[6])
                row["orders"].append({"state": b[0], "symmetry": b[2], "chi": b[4].tolist(), **o})
            res["H"].append(row)
        res["seconds"] = round(time.time() - t0)
        good = [f"{r['name']}: " + "; ".join(f"{o['state']} K {','.join(o['K'])} left {sum(x[2] for x in o['without mass up to order 6'])}" for o in r["orders"]) for r in res["H"] if r["orders"]]
        print(key, kd, len(cs), "+".join(res["hidden"]), "| tried", len(res["H"]), "|", " || ".join(good) or "nothing", f"| {res['seconds']} s {cm.memory():.0f} MB", flush=True)
        with open(out, "a", encoding="utf8", newline="\n") as fo:
            fo.write(json.dumps(res, separators=(",", ":"), default=lambda x: x.item() if hasattr(x, "item") else str(x)) + "\n")


def degree(data, src, out, dmax, keys):
    """For the single condensate with the largest scale and the best pair of every content of SRC: lowest degree at which the terms of W made of the allowed vevs have no common
    weight (an approximate R symmetry holds below it), and the number of massless fields without any gauge charge (geometric moduli)."""
    se.DATA, dmax = Path(data), int(dmax)
    rows = {r["key"]: r for r in map(json.loads, open(src, encoding="utf8"))}
    for key in keys.split(",") if keys else rows:
        r = rows[key]
        m = Content(key)
        t0 = time.time()
        free = sum(not np.any(q) for x in m.f.mult for q in x["high"])
        res = {"key": key, "fields without gauge charge": free, "H": []}
        good = [(min(2 * np.pi * 12 * lv / CAS[k] + 1.61 * float(Fr(K)) for (k, lv, _), K in zip(h["H"], o["K"], strict=True)), -len(h["H"]), n, h, o) for n, h in enumerate(r["H"]) for o in h["orders"] if h["regular"] and o["state"] == "proof" and not o["without mass up to order 6"]]
        good.sort(key=lambda z: z[:3])                                 # largest scale at x = 12, eps = 0.2 first
        pick = [z for z in good if len(z[3]["H"]) == 1][:1] + [z for z in good if len({Fr(lv, CAS[k]) for k, lv, _ in z[3]["H"]}) > 1][:1]
        for _, _, _, h, o in pick:
            hh = [(k, lv, [(i, np.array(x)) for i, x in e]) for k, lv, e in h["H"]]
            g = m.group(hh)
            p = {"matter parity": 2, "none": 1}.get(o["symmetry"], 3)
            v = m.phase(hh, g, p, np.array(o["chi"]))
            al.rt.rf.FULL, al.rt.rf.EVEN, al.rt.rf.ODD = al.rt.rf.sums()
            st = al.rt.Study(m.f)
            at = [n for z in g["vev"] if not v[z["at"]].any() for n in z["at"]]
            st.set_vevs([m.k[n] for n in at])
            st.tables()
            po.deeper(st, dmax)
            mono, row = [], {"H": h["name"], "symmetry": o["symmetry"], "vevs": len(at), "terms by degree": {}, "common weight up to degree": 2}
            for d in range(3, dmax + 1):
                n = 0
                for x in st.monomials((), np.zeros(22, dtype=np.int64), d, d):
                    ids = tuple(st.v[i][0] for i in x)
                    if not m.f.rule_n(ids, [st.vq[i] for i in x]):
                        continue
                    a = sorted(range(d), key=lambda i: ids[i])
                    if st.ten(tuple(ids[i] for i in a), tuple(st.v[x[i]][1] for i in a)):
                        n += 1
                        mono.append(np.bincount(x, minlength=len(at)))
                row["terms by degree"][d] = n
                if mono:
                    a = np.array(mono, float)
                    if np.linalg.matrix_rank(np.c_[a, np.ones(len(a))], 1e-8) > np.linalg.matrix_rank(a, 1e-8):
                        break
                row["common weight up to degree"] = d
            row["visible pairs: wanted, massive"] = m.visible(st, g, v, 12 * p)
            res["H"].append(row)
        res["seconds"] = round(time.time() - t0)
        print(json.dumps(res), f"{cm.memory():.0f} MB", flush=True)
        with open(out, "a", encoding="utf8", newline="\n") as fo:
            fo.write(json.dumps(res, separators=(",", ":")) + "\n")


def moduli(data, out, keys):
    """Massless singlets of zero left momentum (geometric moduli of the untwisted sector) and fields without any gauge charge, per content."""
    se.DATA, res = Path(data), {}
    for key in keys.split(","):
        m = Content(key)
        res[key] = {"fields without gauge charge": sum(not np.any(q) for x in m.f.mult for q in x["high"]), "fields": len(m.f.mult), "rank": int(m.c.rk), "hidden": [f"{k}_{lv}" for k, lv in zip(m.kinds, m.level, strict=True)]}
    print(Counter(r["fields without gauge charge"] for r in res.values()), Counter(r["rank"] for r in res.values()))
    Path(out).write_text(json.dumps(res) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "moduli":
        moduli(*sys.argv[2:5])
    if sys.argv[1] == "degree":
        degree(*sys.argv[2:6], sys.argv[6] if len(sys.argv) > 6 else "")
    if sys.argv[1] == "scan":
        kd = sys.argv[4]
        scan(sys.argv[2], sys.argv[3], json.loads(Path(kd).read_text()) if kd.endswith(".json") else kd, sys.argv[5])
