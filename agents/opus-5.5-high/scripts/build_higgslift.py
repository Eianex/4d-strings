# ruff: noqa: E501, E731, E741, N803, N806
"""build-higgslift: does the fall of the neutral fields weigh the Higgses? (report build-higgslift.md)

store LIST SECONDS   : LIST = two (the strings of two operations with lock), twelve (the 115), new (the 8 of the new lattice): charges, labels, rule masses and products of every string, once each
read LIST DEALS      : best neutral group by the rule, what it lifts, and the same with the masses dealt at random among the multiplets
chiral LIST ...      : net families of fermions and of scalars
ceiling LIST ...     : what no neutral fall can lift
kernel LIST ...      : the same without masses, and by chance
rest LIST ...        : the mass at the origin without the trace of the charges, for what cannot be weighed
anyd LIST ...        : the same with the broken charges readjusted at will
reach LIST           : cost of a neutral set that touches the negative Higgs
"""
import ast
import collections
import glob
import os
import pickle
import re
import sys
import time

import numpy as np

C = collections.Counter
DIR = "local/lift/"
NEW = (24, 8, 5, 6, 0, 30, 34, 26)


def new(n):
    """string of the new lattice, as build_vac24.load"""
    import build_freeweak as FW
    Z = FW.rule12()
    line = next(x for x in open(DIR + "build_freeweak_strings.txt") if x.startswith(f"{n} |"))
    z = ast.literal_eval(re.search(r"labels (\(.*?\))", line)[1])
    S = np.array(ast.literal_eval(line.split("place36 ")[1].split(" | ")[0])) / 36
    s, o, _ = FW.string(z, [(b + 1, FW.locked(z[b])) for b in (1, 2) if FW.locked(z[b])], S)
    FW.relabel(s, o)
    return s, Z.Rule12(s), [(f"N{n}", S)]


def twelve(n):
    """string N of the 115 with all its places"""
    import build_noswap as A
    L = [r for r in A.places() if r.split(":")[0] == str(n)]
    s = A.string(L[0].split(" |")[0])
    return s, A.T12.Rule12(s), [(r.split(" |")[0], np.array(ast.literal_eval(r.split("| place36 ")[1].split(" | V72")[0])) / 36) for r in L]


def two(nm):
    from build_choose import Rule
    from build_noright import where
    s, p = where(nm)
    return s, Rule(s), [(nm, np.array(p.S))]


def listing(what):
    if what == "two":
        return [f"{k}:{n}" for k in range(20) for n, z in enumerate(pickle.load(open(f"local/nolock/good{k}.pkl", "rb"))) if len(z[4]) and "A7@2" in z[4]]
    if what == "twelve":
        import build_noswap as A
        return list(dict.fromkeys(r.split(":")[0] for r in A.places()))
    return list(NEW)


def store(what, seconds="100"):
    import build_onetest as O
    t0, todo = time.time(), listing(what)
    os.makedirs(DIR + what, exist_ok=True)
    seen = {}
    for f in glob.glob(DIR + what + "/*.pkl"):
        d = pickle.load(open(f, "rb"))
        if "p" in d:
            seen[d["sig"]] = d["name"]
    for nm in todo:
        out = DIR + what + "/" + str(nm).replace(":", "_") + ".pkl"
        if os.path.exists(out):
            continue
        if time.time() - t0 > float(seconds):
            break
        t1 = time.time()
        if what == "two":
            from build_choose import string
            s = string(*nm.split(":"))
            f = s.out["f"][0]
            G = np.round(f @ f.T * 72).astype(int)
            sig = nm.split(":")[0], len(f), len(s.out["s"][0]), len(s.roots), int((G**2).sum()), int((G**3).sum()), int((G**4).sum())
            if sig in seen:
                pickle.dump(dict(twin=seen[sig], name=nm), open(out, "wb"))
                continue
        else:
            sig = str(nm)
        s, Q, sel = globals()[what](nm)
        m, comp = O.rule_masses(s, Q)
        from build_choose import strong
        o = np.flatnonzero(Q.hand == 6)
        I, J = np.nonzero(np.triu(Q.N[np.ix_(o, o)], 1))
        unit = np.r_[np.zeros(6, int), np.full(3, 12 if what != "two" else 6)]
        K = [Q.at[tuple((-Q.w[o[i]] - Q.w[o[j]]).tolist()) + tuple((unit - Q.r[o[i]] - Q.r[o[j]]).tolist())] for i, j in zip(I, J, strict=True)]
        back = {int(x): i for i, x in enumerate(o)}
        K = np.array([back[int(k)] for k in K], int)
        z = np.flatnonzero(Q.hand == 0)
        pickle.dump(dict(name=str(nm), sig=sig, p=Q.p[o], m=m[o], comp=np.array([min(comp[i], comp[Q.conj[i]]) for i in o]), root=Q.root[np.ix_(o, o)], prod=np.c_[I, J, K], sec=Q.sec[o], ids=o, pz=Q.p[z], mz=m[z], sel=sel, strong=strong(s) if any(w == 2 for _, _, w in s.G) else np.zeros((1, 32 if Q.p.shape[1] == 32 else Q.p.shape[1])), forces="+".join(f"{a}@{w}" for a, _, w in s.G), fp=s.out["f"][0], roots=np.array(s.roots)), open(out, "wb"))
        seen[sig] = str(nm)
        print(nm, len(o), "products", len(K), round(time.time() - t1), "s", flush=True)
    print("done", len(glob.glob(DIR + what + "/*.pkl")), "of", len(todo), flush=True)


class Case:
    """one place of a stored string: kinds of its ordinary scalars"""
    def __init__(self, d, S):
        d = d | {"prod": np.unique(np.sort(d["prod"], axis=1), axis=0) if len(d["prod"]) else d["prod"]}        # every product was stored once for each pair
        self.d, self.p = d, d["p"]
        a, b, x, c = S
        L = np.round(2 * self.p @ S.T).astype(int)
        self.col, self.weak = (L[:, :2] != 0).any(1), L[:, 3] != 0
        y = x - (x @ a) * (2 * a + b) / 3 - (x @ b) * (a + 2 * b) / 3 - (x @ c) * c / 2
        self.y = np.round(self.p @ y, 3)
        self.hid = np.abs(self.p @ d["strong"].T).max(1) > 1e-6
        self.neutral = ~self.col & ~self.weak & (np.abs(self.y) < 1e-6) & (L == 0).all(1)
        self.higgs = self.weak & ~self.col & ~self.hid
        n = len(self.p)
        self.bad = d["root"].copy()
        for z in d["prod"]:
            for i, j in ((0, 1), (1, 0), (0, 2), (2, 0), (1, 2), (2, 1)):
                self.bad[z[i], z[j]] = True
        self.bad[np.arange(n), np.arange(n)] = False

    def index(self):
        """Higgses by the sign of the hypercharge, whole doublets"""
        h = self.higgs
        return int((h & (self.y > 1e-6)).sum()) // 2, int((h & (self.y < -1e-6)).sum()) // 2

    def group(self, mu, limit=8, free=None):
        from build_readafter import first
        v = np.flatnonzero(self.neutral & ~self.hid if free is None else free)
        if not len(v):
            return None
        g = first(self.p[v], mu[v], self.bad[np.ix_(v, v)], limit=limit)
        return None if g is None else (g[0], v[g[2] > 1e-6], g[2][g[2] > 1e-6], g[1])

    def mass(self, on, u, seed=0):
        """tree mass matrix per unit of x: sum over the third field of |sum_S sqrt(u_S) lambda|^2, couplings of size one and random phases; products of the same multiplets are not related"""
        n, rng = len(self.p), np.random.default_rng(seed)
        M, at = np.zeros((n, n), complex), {int(i): np.sqrt(w) for i, w in zip(on, u, strict=True)}
        for z in self.d["prod"]:
            k = [i for i in range(3) if int(z[i]) in at]
            if len(k) == 1:
                i, j = (int(z[q]) for q in range(3) if q != k[0])
                c = at[int(z[k[0]])] * np.exp(2j * np.pi * rng.random())
                M[i, j] += c
                if i != j:
                    M[j, i] += c
        return M

    def lift(self, mu, on, u):
        """for the negative ordinary scalars with colour or weak force: number, how many still fall in the directions without mass, and the least x that lifts all"""
        M = self.mass(on, u)
        K = (np.abs(M)**2).sum(1)
        out = {}
        for what, w in (("weak", self.higgs), ("colour", self.col), ("hidden and weak", self.weak & ~self.col & self.hid), ("electric", ~self.col & ~self.weak & (np.abs(self.y) > 1e-6))):
            v = np.flatnonzero(w)
            neg = v[mu[v] < 0]
            if not len(neg):
                out[what] = 0, 0, 0, 0.
                continue
            A = (M.conj().T @ M)[np.ix_(v, v)]
            e, U = np.linalg.eigh(A)
            Z = U[:, e < 1e-9]
            left = int((np.linalg.eigvalsh(Z.conj().T @ np.diag(mu[v]) @ Z) < -1e-9).sum()) if Z.shape[1] else 0
            x = np.inf
            if not left:
                f = lambda t, v=v, A=A: np.linalg.eigvalsh(np.diag(mu[v]) + t * A)[0]
                lo, hi = 0., 1.
                while f(hi) < 0 and hi < 1e4:
                    hi *= 2
                for _ in range(40):
                    q = (lo + hi) / 2
                    lo, hi = (q, hi) if f(q) < 0 else (lo, q)
                x = hi
            out[what] = len(neg), int((K[neg] > 1e-9).sum()), left, round(float(x), 3)
        return out


def read(what, deals="3", only=""):
    """one line for each place; fields are counted as states"""
    rows = []
    for f in sorted(glob.glob(DIR + what + "/*.pkl")):
        d = pickle.load(open(f, "rb"))
        if "twin" in d or (only and d["name"] not in only.split(",")):
            continue
        uq, at = np.unique(d["comp"], return_inverse=True)
        val = np.array([d["m"][at == j][0] for j in range(len(uq))])
        rng = np.random.default_rng(5)
        mus = [d["m"]] + [val[rng.permutation(len(uq))][at] for _ in range(int(deals))]
        for nm, S in d["sel"]:
            c = Case(d, S)
            r = dict(name=nm, forces=d["forces"], index=c.index(), odd=float(d["mz"].min()) if len(d["mz"]) else None, low={k: round(float(d["m"][w].min()), 4) if w.any() else None for k, w in (("neutral", c.neutral & ~c.hid), ("weak", c.higgs), ("colour", c.col))}, res=[])
            for mu in mus:
                g = c.group(mu)
                if g is None or g[0] > -1e-9:
                    r["res"].append(None)
                    continue
                r["res"].append((round(g[0], 4), len(g[1]), c.lift(mu, g[1], g[2]), d["ids"][g[1]].tolist(), np.round(g[2], 3).tolist()))
            rows.append(r)
            z = r["res"][0]
            print(nm, "| Hu, Hd", r["index"], "| lowest", r["low"], "| odd", None if r["odd"] is None else round(r["odd"], 3), "| group", z and z[:2], "| (negative, touched, still falling, x)", z and z[2], flush=True)
    pickle.dump(rows, open(DIR + f"read_{what}.pkl", "wb"))
    total(what)


def total(what):
    rows = pickle.load(open(DIR + f"read_{what}.pkl", "rb"))
    ok = lambda z, k: z[2][k][2] == 0
    for t in range(len(rows[0]["res"])):
        R = [(r, r["res"][t]) for r in rows]
        G = [z for _, z in R if z]
        W = [z for z in G if z[2]["weak"][0]]
        Q = [z for z in G if z[2]["colour"][0]]
        al = ("weak", "colour", "hidden and weak", "electric")
        print(what, "own masses" if not t else f"dealt {t}", "| places", len(R), "with a falling neutral group", len(G), "| with a negative Higgs", len(W), "some Higgs touched", sum(z[2]["weak"][1] > 0 for z in W), "every Higgs lifted", sum(ok(z, "weak") for z in W), "| with negative colour", len(Q), "all lifted", sum(ok(z, "colour") for z in Q), "| nothing of ours left falling", sum(all(ok(z, k) for k in al) for z in G), "of them without any negative at the start", sum(all(z[2][k][0] == 0 for k in al) for z in G), "| one doublet left, rest lifted", sum(z[2]["weak"][2] == 2 and all(ok(z, k) for k in al[1:]) for z in G), flush=True)


def net(d, S):
    """net content of the fermions and of the ordinary scalars, both in the hand of the products scalar . fermion . fermion = 0: (Q, u, d, L or H_d, e), one family of fermions positive"""
    a, b, x, c = S
    y = x - (x @ a) * (2 * a + b) / 3 - (x @ b) * (a + 2 * b) / 3 - (x @ c) * c / 2
    fw, pw = np.round(72 * d["fp"]).astype(int), np.round(72 * d["p"]).astype(int)
    at, s = C(map(tuple, pw.tolist())), [0, 0]
    for i in range(len(fw)):
        q = fw[i] + fw[i + 1:]
        for v in q[(q**2).sum(1) == 2 * 72**2].tolist():
            s[0] += at[tuple(-k for k in v)]
            s[1] += at[tuple(v)]
    out, P = [], np.round(d["fp"] @ np.array([a, b, c]).T).astype(int)
    yq = np.abs((d["fp"] @ y)[(P == (1, 0, 1)).all(1) | (P == (0, 1, 1)).all(1)])
    yq = min(yq[yq > 1e-6])
    for X in (d["fp"], d["p"]):
        n, Y, r = np.round(X @ np.array([a, b, c]).T).astype(int), X @ y / yq / 6, []
        for l, v in (((1, 0, 1), 1 / 6), ((0, 1, 0), -2 / 3), ((0, 1, 0), 1 / 3), ((0, 0, 1), -1 / 2), ((0, 0, 0), 1)):
            m = l[1], l[0], l[2]
            g = [((n == k).all(1) & (np.abs(Y - z) < 1e-3)).sum() for k in (l, m) for z in (v, -v)]
            r.append([g[0] - g[3], g[1] - g[2]] if l[0] != l[1] else [g[0] - g[1], 0])
        out.append(np.array(r).T)
    f, b = out
    k = 0 if f[0, 0] else 1                                                # the sign of Y that makes a family
    f, b = f[k], b[k]
    z = np.sign(f[0])
    return (z * f).tolist(), (z * b * (1 if s[0] > s[1] else -1)).tolist(), s


def chiral(*lists):
    """net content of every place, and whether the net scalars can be lifted by any neutral field"""
    for what in lists:
        T = C()
        for f in sorted(glob.glob(DIR + what + "/*.pkl")):
            d = pickle.load(open(f, "rb"))
            if "twin" in d:
                continue
            for nm, S in d["sel"]:
                f, b, s = net(d, S)
                T[tuple(f), tuple(b)] += 1
                print(nm, "fermions", f, "scalars", b, "products by hand", s, flush=True)
        print(what, "TOTAL (Q, u, d, L, e)", flush=True)
        for (f, b), n in T.most_common():
            print("   ", n, "places | fermions", f, "| scalars", b)


def reach(what, limit="6"):
    """is there any charge-zero set of neutral fields without products among them that touches a negative Higgs (or coloured scalar) with a fifth of its weight, and what does it cost against the best one?"""
    T = C()
    for f in sorted(glob.glob(DIR + what + "/*.pkl")):
        d = pickle.load(open(f, "rb"))
        if "twin" in d:
            continue
        from build_readafter import first
        for nm, S in d["sel"]:
            c, mu, o = Case(d, S), d["m"], []
            v = np.flatnonzero(c.neutral & ~c.hid)
            if not len(v):
                continue
            g0 = c.group(mu, int(limit))
            for k, w in (("weak", c.higgs), ("colour", c.col)):
                neg = w & (mu < 0)
                if not neg.any():
                    continue
                j = np.zeros(len(mu), bool)
                for z in d["prod"]:
                    for q in range(3):
                        if neg[z[(q + 1) % 3]] or neg[z[(q + 2) % 3]]:
                            j[z[q]] = True
                T[k, "places with a negative one"] += 1
                T[k, "some neutral field has a product with it"] += bool(j[v].any())
                g = first(c.p[v], mu[v], c.bad[np.ix_(v, v)], need=j[v], limit=int(limit)) if j[v].any() else None
                T[k, "in a set with charge zero"] += g is not None
                if g is not None:
                    T[k, "that falls"] += g[0] < -1e-9
                    on = v[g[2] > 1e-6]
                    L = c.lift(mu, on, g[2][g[2] > 1e-6])
                    T[k, "and lifts all of that kind"] += g[0] < -1e-9 and L[k][2] == 0
                    o.append((k, "cost", round(g[0], 4), "fields", len(on), L))
                else:
                    o.append((k, "neutral with product", int(j[v].sum()), "no set"))
            print(nm, "best", g0 and round(g0[0], 4), *o, flush=True)
    print(what, *sorted(T.items()), sep="\n   ")


def ceiling(*lists):
    """every neutral field that can take part in a set with charge zero turned on at once, products among them forgotten: what still falls then cannot be lifted by any neutral fall at third order.  Also with the neutral ones that feel the lock"""
    from build_readafter import zero
    for what in lists:
        T = C()
        for f in sorted(glob.glob(DIR + what + "/*.pkl")):
            d = pickle.load(open(f, "rb"))
            if "twin" in d:
                continue
            for nm, S in d["sel"]:
                c, mu, o = Case(d, S), d["m"], []
                for who, v in (("blind to the lock", np.flatnonzero(c.neutral & ~c.hid)), ("any neutral", np.flatnonzero(c.neutral))):
                    on = v[zero(c.p[v])] if len(v) else v
                    L = c.lift(mu, on, np.full(len(on), 1 / max(len(on), 1)))
                    for k in ("weak", "colour"):
                        T[who, k, "places with a negative one"] += L[k][0] > 0
                        T[who, k, "all could be lifted"] += L[k][0] > 0 and L[k][2] == 0
                        T[who, k, "one doublet left"] += k == "weak" and L[k][0] > 0 and L[k][2] == 2
                    T[who, "both kinds", "nothing negative left"] += L["weak"][2] == 0 and L["colour"][2] == 0
                    T[who, "both kinds", "nothing negative left, something at the start"] += L["weak"][2] == 0 and L["colour"][2] == 0 and L["weak"][0] + L["colour"][0] > 0
                    T[who, "both kinds", "colour lifted and one doublet left"] += L["weak"][2] == 2 and L["colour"][2] == 0
                    o.append((who, len(on), {k: L[k][:3] for k in ("weak", "colour", "electric")}))
                print(nm, *o, flush=True)
        print(what, *sorted(T.items()), sep="\n   ")


def kernel(*lists):
    """the same without masses: fields of each kind that no neutral field can weigh (states), and how often the negative ones could all be lifted when the masses are dealt at random"""
    from build_readafter import zero
    for what in lists:
        T = C()
        for f in sorted(glob.glob(DIR + what + "/*.pkl")):
            d = pickle.load(open(f, "rb"))
            if "twin" in d:
                continue
            uq, at = np.unique(d["comp"], return_inverse=True)
            val = np.array([d["m"][at == j][0] for j in range(len(uq))])
            rng = np.random.default_rng(5)
            mus = [d["m"]] + [val[rng.permutation(len(uq))][at] for _ in range(5)]
            for nm, S in d["sel"]:
                c, o = Case(d, S), {}
                v = np.flatnonzero(c.neutral)
                on = v[zero(c.p[v])] if len(v) else v
                M = c.mass(on, np.full(len(on), 1 / max(len(on), 1)))
                for k, w in (("weak", c.higgs), ("colour", c.col)):
                    w = np.flatnonzero(w)
                    A = (M.conj().T @ M)[np.ix_(w, w)]
                    r = int((np.linalg.eigvalsh(A) > 1e-9).sum()) if len(w) else 0
                    o[k] = len(w), len(w) - r
                u, n = c.index()
                o["net doublets"] = abs(u - n)
                T["places"] += 1
                T["some Higgs cannot be weighed"] += o["weak"][1] > 0
                T["some coloured scalar cannot be weighed"] += o["colour"][1] > 0
                T["both kinds all weighed"] += o["weak"][1] == 0 and o["colour"][1] == 0
                T["colour all weighed, one doublet left"] += o["weak"][1] == 2 and o["colour"][1] == 0
                T["net doublets not zero"] += u != n
                e = []
                for i, mu in enumerate(mus):
                    L = c.lift(mu, on, np.full(len(on), 1 / max(len(on), 1)))
                    a, b = L["weak"][0] + L["colour"][0], L["weak"][2] + L["colour"][2]
                    e.append((a, b))
                    q = "own masses" if not i else "dealt (five deals)"
                    T[q + ": something negative"] += a > 0
                    T[q + ": something negative and all of it can be lifted"] += a > 0 and b == 0
                print(nm, d["forces"], "(states, without mass whatever neutral is on)", o, "| negative states, left", e[0], "| lowest weak and colour", [round(float(d["m"][w].min()), 4) if w.any() else None for w in (c.higgs, c.col)], flush=True)
        print(what, *sorted(T.items()), sep="\n   ")


def rest(*lists):
    """mass^2 at the origin without the trace of the charges (units U = g^2 M_s^2 / 48 pi^2): least value among the coloured and electric scalars that no neutral field can weigh (in order twelve: the twins of the light fermions), and among the Higgses; then the same pieces dealt at random"""
    from build_readafter import zero
    U = 1 / (48 * np.pi**2)
    for what in lists:
        T = C()
        for f in sorted(glob.glob(DIR + what + "/*.pkl")):
            d = pickle.load(open(f, "rb"))
            if "twin" in d:
                continue
            tr = d["p"] @ d["p"].sum(0) / 2
            r = d["m"] / U - tr
            uq, at = np.unique(d["comp"], return_inverse=True)
            val = np.array([r[at == j][0] for j in range(len(uq))])
            assert max(np.ptp(r[at == j]) for j in range(len(uq))) < 1e-6
            rng = np.random.default_rng(5)
            rs = [r] + [val[rng.permutation(len(uq))][at] for _ in range(5)]
            for nm, S in d["sel"]:
                c, o = Case(d, S), []
                v = np.flatnonzero(c.neutral)
                on = v[zero(c.p[v])] if len(v) else v
                M = c.mass(on, np.full(len(on), 1 / max(len(on), 1)))
                Z = {}
                for k, w in (("colour", c.col), ("electric", ~c.col & ~c.weak & (np.abs(c.y) > 1e-6)), ("Higgs", c.higgs)):
                    w = np.flatnonzero(w)
                    if len(w):
                        e, V = np.linalg.eigh((M.conj().T @ M)[np.ix_(w, w)])
                        Z[k] = w, V[:, e < 1e-9]
                for i, x in enumerate([d["m"] / U, *rs]):
                    low = {k: np.linalg.eigvalsh(V.conj().T @ np.diag(x[w]) @ V) if V.shape[1] else np.array([np.inf]) for k, (w, V) in Z.items()}
                    a, b = (min([np.inf, *low.get(k, [])]) for k in ("colour", "electric"))
                    h = low.get("Higgs", np.array([np.inf]))
                    q = "total" if not i else "without trace" if i == 1 else "without trace, dealt (five deals)"
                    T[q, "0 places"] += 1
                    T[q, "1 colour positive"] += a > 1e-6
                    T[q, "2 colour and electric positive"] += min(a, b) > 1e-6
                    T[q, "3 the same by more than 4 units"] += min(a, b) > 4
                    T[q, "4 colour and electric positive, some Higgs negative"] += min(a, b) > 1e-6 and h.min() < -1e-6
                    T[q, "5 colour and electric positive, one doublet negative"] += min(a, b) > 1e-6 and (h < -1e-6).sum() == 2
                    T[q, "6 colour and electric positive, no Higgs negative"] += min(a, b) > 1e-6 and h.min() > -1e-6
                    if i < 2:
                        o.append((q, [round(float(z), 1) for z in (a, b, h.min())], "negative doublets", int((h < -1e-6).sum()) // 2))
                print(nm, d["forces"], "(colour, electric, Higgs)", *o, flush=True)
        print(what, *sorted(T.items()), sep="\n   ")


def least(c, mu, q, N):
    """highest value that the least mass of the fields q can take when the charges broken by the neutral fields N are readjusted at will (m + p.D), and the combination that fixes it; None = no limit"""
    from scipy.optimize import linprog
    if not len(q):
        return None, None
    u, s, vt = np.linalg.svd(c.p[N], full_matrices=False)
    T = vt[:(s > 1e-8).sum()]
    r = linprog(mu[q], A_eq=np.r_[(c.p[q] @ T.T).T, np.ones((1, len(q)))], b_eq=np.r_[np.zeros(len(T)), 1], bounds=(0, 1))
    return (None, None) if r.x is None else (float(r.fun), q[r.x > 1e-7])


def anyd(what, deals="3", only=""):
    """with every neutral on and any readjustment of the broken charges: what stays negative among the fields that no neutral weighs"""
    tot = C()
    for f in sorted(glob.glob(DIR + what + "/*.pkl")):
        d = pickle.load(open(f, "rb"))
        if "twin" in d or (only and d["name"] not in only.split(",")):
            continue
        uq, at = np.unique(d["comp"], return_inverse=True)
        val = np.array([d["m"][at == j][0] for j in range(len(uq))])
        rng = np.random.default_rng(5)
        mus = [d["m"]] + [val[rng.permutation(len(uq))][at] for _ in range(int(deals))]
        for nm, S in d["sel"]:
            c = Case(d, S)
            N = np.flatnonzero(c.neutral)
            can = {int(t) for z in c.d["prod"] for s in z if c.neutral[s] for t in z if t != s}
            q = np.array([i for i in np.flatnonzero(~c.neutral) if int(i) not in can], int)
            q2 = q[~c.higgs[q]]
            for k, mu in enumerate(mus):
                a, b = least(c, mu, q, N)[0] if len(N) else float(mu[q].min()), least(c, mu, q2, N)[0] if len(N) and len(q2) else None
                al, bl = a is None or a >= -1e-9, b is None or b >= -1e-9
                tot["string" if k == 0 else "dealt", "all" if al else "all but Higgses" if bl else "no"] += 1
                if k == 0:
                    print(nm, "| unweighed", len(q), "| highest least", a if a is None else round(a, 4), "| Higgses aside", b if b is None else round(b, 4), flush=True)
    for k in sorted(tot):
        print("  ", k, tot[k])


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
