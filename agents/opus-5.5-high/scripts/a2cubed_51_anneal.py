# ruff: noqa: E501
"""Annealing over vacuum sets with a protected H_u, in orders of vevs (a2cubed-51).

export: every mass and Yukawa term made of the even neutral components with at most K vevs (all selection rules), as 64-bit masks.
Orders of a set: the size of the r-th singular value of a matrix with entries eps^k is eps^(c_r - c_(r-1)), c_r = least cost of r disjoint
entries (generic coefficients). The light H_d is the true null vector of the H_u L matrix: its component j has order M_j - min M, with M_j the
least cost of the complete matching without L_j. Light and heavy fields mix: the Yukawa matrices are enlarged with the heavy rows and columns.
Protection: a covector (one linear programme) forbids h L v_1 ... v_k for every k. D = 0: all |v|^2 > 0, every charge but Y broken.
A set found is a statement of existence for generic coefficients; the best value of a search is not a bound.
Run: python FILE export VACUA.jsonl LINE K OUT.npz [group of that line] | python FILE run IN.npz OUT.jsonl SECONDS SEED MODE [key=value ...]
Options: pair, easy, yuk, force, miss (price of a mass without any term), temp, keep, h (index of H_u), start=FILE.
MODE: protected, delay:FILE (terms of a2cubed_27_mu.py that must be absent), or an integer N: no mu term with fewer than N vevs (all rules, N <= K + 1).
"""

import json
import sys
import time

import numpy as np
from scipy.optimize import linear_sum_assignment, linprog, nnls

BIG = 14.0  # price of an entry without any term up to K vevs
NEVER = 26.0  # an up entry forbidden at every order by the charges
NO = 60.0  # forbidden by the kept group


def export(path, line, k, out, *chi):
    """chi: "N:c1,c2,..." a character of the label group in place of the group kept by the set of that line."""
    import gc

    import a2cubed_51_cone as cone
    import a2cubed_51_sets as cs
    import a2cubed_proton_vacuum as pv
    from a2cubed_51_cone import HU, W3, D, E, L, Q, U

    r = cone.vacua(path)[int(line)]
    m = cone.Model(r["row"])
    m.symmetry([(np.array([int(v) for v in c.split(":")[1].split(",")], dtype=object), int(c.split(":")[0])) for c in chi] or pv.kept(m.g, cone.positions(m, r)))
    t0 = time.time()
    sup, k = {}, int(k)
    t = cs.Terms(m, k, k)
    t.st.S = t.st.O = None
    gc.collect()
    sets = {n: cone.sets(m, x) for n, x in (("Q", Q), ("Qb", (1, 0, 1, -1)), ("u", U), ("ub", (0, 1, 0, 4)), ("d", D), ("db", (0, 1, 0, -2)), ("L", L), ("H", HU), ("e", E), ("eb", (0, 0, 0, -6)), ("W", W3))}
    where = {i: (n, a) for n, x in sets.items() for a, i in enumerate(x)}
    for ids, terms in t.sup.items():
        w = sorted(where[i] for i in ids)
        key = "-".join(n for n, _ in w)
        for x, ks in terms.items():
            sup.setdefault(key, []).append(([a for _, a in w], min(ks), sum(1 << v for v in x)))
    data = {"sets": json.dumps({n: [m.name(i) for i in x] for n, x in sets.items()}), "row": m.row, "K": k,
            "vev": np.array([m.g.comp[i] for i in m.vev]), "q": m.qf[m.vev], "t": m.tf, "r": m.r[m.vev] / 6.0, "charges": m.qf, "rB": m.r / 6.0,
            "pos": json.dumps(sets), "rank": m.g.r, "h": sorted({c[2] for c in m.cubic_up()}),
            "even": np.array([[m.ok(a, b) for b in sets["L"]] for a in sets["H"]]),
            "bad": np.array([[pv.roots_left(m.g, [m.neutral.index(i)])] for i in m.vev])}
    for key, v in sup.items():
        data[f"T {key} at"] = np.array([a for a, _, _ in v], np.int16)
        data[f"T {key} k"] = np.array([b for _, b, _ in v], np.int8)
        data[f"T {key} x"] = np.array([c for _, _, c in v], np.uint64)
    np.savez_compressed(out, **data)
    print("content", m.row, "vevs", len(m.vev), "sets", {n: len(x) for n, x in sets.items()}, {a: len(b) for a, b in sup.items()}, f"{time.time() - t0:.0f} s", flush=True)


def costs(c):
    """[c_1, c_2, ...]: least costs of r disjoint entries, increments = orders of the singular values (r = 1 ... min shape)."""
    a, b = c.shape
    out, last = [], 0.0
    n = min(a, b)
    for r in range(1, n + 1):  # pad: a - r dummy columns and b - r dummy rows
        x = np.zeros((a + b - r, a + b - r))
        x[:a, :b] = c
        x[a:, b:] = 1e6
        i, j = linear_sum_assignment(x)
        s = float(x[i, j].sum())
        out.append(s - last)
        last = s
    return out


class Data:
    def __init__(self, path):
        z = np.load(path)
        self.z = {k: z[k] for k in z.files}
        self.sets, self.pos = json.loads(str(z["sets"])), json.loads(str(z["pos"]))
        self.n = len(z["vev"])
        self.q, self.t, self.r, self.rank, self.K = z["q"], z["t"], z["r"], int(z["rank"]), int(z["K"])
        self.even = z["even"]
        self.tm = {k[2:-3]: (z[k], z[k[:-2] + "k"], z[k[:-2] + "x"]) for k in z.files if k.startswith("T ") and k.endswith(" at")}
        self.h = [self.pos["H"].index(i) for i in z["h"]]
        self.same = {}
        for k, (i, _) in enumerate(z["vev"].tolist()):
            self.same.setdefault(i, []).append(k)
        self.charges, self.rB = z["charges"], z["rB"]

    def table(self, key, shape, mask, order=None):
        """Lowest order of every entry with the vevs of `mask`."""
        out = np.full(shape, BIG)
        if key in self.tm:
            at, k, x = self.tm[key]
            on = (x & ~mask) == 0
            np.minimum.at(out, tuple(at[on].T), k[on].astype(float))
        return out


class Score:
    def __init__(self, d, h=None, mode="protected", want=None):
        self.d, self.h, self.mode = d, d.h[0] if h is None else h, mode
        self.lc = np.flatnonzero(d.even[self.h])
        i = [d.pos["H"][self.h]], [d.pos["L"][j] for j in self.lc]
        self.mu = np.hstack([d.charges[i[0]] + d.charges[i[1]], d.rB[i[0]] + d.rB[i[1]] + 1])
        self.v = np.hstack([d.q, d.r])
        self.want = {"bottom": 3, "tau": 3} | (want or {})

    def mask(self, a):
        return np.uint64(sum(1 << int(i) for i in np.flatnonzero(a)))

    def flat(self, a):
        on = np.flatnonzero(a)
        q = self.d.q[on]
        miss = self.d.rank - (np.linalg.matrix_rank(q, 1e-7) if len(on) else 0)
        n = len(on)
        z = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[q.T, np.zeros(q.shape[1])], b_eq=-self.d.t, A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n),
                    bounds=[(0, None)] * n + [(0, 1)], method="highs")
        return int(miss), not (z.status == 0 and z.x[-1] > 1e-6)

    def protected(self, a):
        v = self.v[np.flatnonzero(a)]
        n = v.shape[1]
        z = linprog(np.r_[np.zeros(n), -1], A_ub=np.vstack([np.c_[-v, np.zeros(len(v))], np.c_[-self.mu, np.ones(len(self.mu))]]), b_ub=np.zeros(len(v) + len(self.mu)),
                    bounds=[(-1, 1)] * (n - 3) + [(0, 1)] * 3 + [(0, None)], method="highs")
        return z.status == 0 and z.x[-1] > 1e-6

    def orders(self, a):
        """Orders of everything, or None if the doublets fail."""
        d, m = self.d, self.mask(a)
        s = {k: len(v) for k, v in d.pos.items()}
        hl = d.table("H-L", (s["H"], s["L"]), m)
        hl[~d.even] = NO
        out = {"mu": float(hl[self.h].min())}
        rows = [i for i in range(s["H"]) if i != self.h]
        x = hl[rows]
        i, j = linear_sum_assignment(x)  # rows all matched
        # M_j for the L that may be H_d
        mj = {}
        for c in self.lc:
            y = x.copy()
            y[:, c] = NO
            p, q = linear_sum_assignment(y)
            mj[c] = float(y[p, q].sum())
        low = min(mj.values())
        hd = min(mj, key=mj.get)
        mix = np.full(s["L"], NO)
        for c, v in mj.items():
            mix[c] = v - low
        out["L"], out["H_d"] = costs(np.delete(x, hd, 1)), {d.sets["L"][c]: v - low for c, v in mj.items() if v - low < 12}
        for n, b in (("d", "db"), ("u", "ub"), ("e", "eb"), ("Q", "Qb")):
            if s[b]:
                key = "-".join(sorted((n, b)))
                t = d.table(key, (s[n], s[b]) if key.startswith(n + "-") else (s[b], s[n]), m)
                out[n] = costs(t)
                self_t = t if key.startswith(n + "-") else t.T
            else:
                self_t = np.zeros((s[n], 0))
            out["_" + n] = self_t
        if s["W"]:
            t = d.table("W-W", (s["W"], s["W"]), m)
            t = np.minimum(t, t.T)
            out["W"] = costs(t)
        # up: rows Q + ubar, columns u + Qbar
        up = np.full((s["Q"], s["u"]), BIG)
        at, k, x3 = d.tm["H-Q-u"]
        on = ((x3 & ~m) == 0) & (at[:, 0] == self.h)
        np.minimum.at(up, (at[on, 1], at[on, 2]), k[on].astype(float))
        qa = d.q[np.flatnonzero(a)].T
        for i, j in zip(*np.nonzero(up >= BIG), strict=True):  # no term up to K vevs: do the charges allow one at a higher order?
            z = d.charges[d.pos["Q"][i]] + d.charges[d.pos["u"][j]] + d.charges[d.pos["H"][self.h]]
            if nnls(qa, -z)[1] > 1e-7:
                up[i, j] = NEVER
        out["up"] = self.light(up, out["_u"].T, out["_Q"])
        dn = np.full((s["Q"], s["d"]), BIG)
        at, k, x3 = d.tm["L-Q-d"]
        on = (x3 & ~m) == 0
        np.minimum.at(dn, (at[on, 1], at[on, 2]), k[on] + mix[at[on, 0]])
        out["down"] = self.light(np.minimum(dn, BIG), out["_d"].T, out["_Q"])
        le = np.full((s["L"], s["e"]), BIG)
        at, k, x3 = d.tm["L-L-e"]
        on = (x3 & ~m) == 0
        np.minimum.at(le, (at[on, 0], at[on, 2]), k[on] + mix[at[on, 1]])
        np.minimum.at(le, (at[on, 1], at[on, 2]), k[on] + mix[at[on, 0]])
        keep = [i for i in range(s["L"]) if i != hd]
        out["lepton"] = self.light(np.minimum(le, BIG)[keep], out["_e"].T, x.T[keep])
        # bottom with the Q of the top?
        out["top"] = [int(q) for q, k0 in zip(*np.nonzero(up == 0), strict=True)]
        return {k: v for k, v in out.items() if not k.startswith("_")}

    @staticmethod
    def light(y, heavy_rows, heavy_cols):
        """Orders of the three light singular values of [[y, heavy_cols], [heavy_rows, 0]] beyond the heavy part."""
        a, b, c, e = *y.shape, heavy_rows.shape[0], heavy_cols.shape[1]
        x = np.full((a + c, b + e), 1e3)
        x[:a, :b] = y
        x[a:, :b] = heavy_rows
        x[:a, b:] = heavy_cols
        r = costs(x)
        return sorted(r)[-3:] if False else tail(x, a, b, c, e)


def tail(x, a, b, c, e):
    """Costs with the c heavy rows and e heavy columns all used and r light entries more, r = 0 ... 3: differences."""
    n, out = min(a - e, b - c), []
    for r in range(n + 1):  # a - e - r rows and b - c - r columns of the light part stay out
        k1, k2 = a - e - r, b - c - r
        y = np.full((a + c + k2, b + e + k1), 1e4)
        y[: a + c, : b + e] = x
        y[:a, b + e:] = 0
        y[a + c:, :b] = 0
        i, j = linear_sum_assignment(y)
        out.append(float(y[i, j].sum()))
    return [round(v - w, 3) for v, w in zip(out[1:], out, strict=False)]


# ---------------------------------------------------------------- forces with natural masses
MZ = 91.19
INV = np.array([1 / 0.118, 127.95 * 0.2312, 127.95 * 0.7688])
SM, SUSY, KK = np.array([-7, -19 / 6, 41 / 6]), np.array([4.0, 25 / 6, 25 / 6]), np.array([2, 2, 10 / 3])
DB = {"Q": (2, 3, 1 / 3), "u": (1, 0, 8 / 3), "d": (1, 0, 2 / 3), "L": (0, 1, 1), "e": (0, 0, 2), "W": (0, 2, 0)}
UNIT = np.log(1.2209e19 / np.sqrt(32 * np.pi) / 5.27e17)
EPS = np.log(1 / np.array([0.5, 0.4, 0.33, 0.27, 0.22, 0.18, 0.14, 0.1, 0.07, 0.05]))
XS = np.arange(5, 25, 0.25)


def natural(o, m_s=1e3):
    """(least miss, eps, 1/alpha_st) with every mass eps^k / sqrt(alpha')."""
    lm = np.log(5.27e17 * np.sqrt(4 * np.pi / XS))
    base = INV - np.outer(XS, KK) - np.outer(lm - np.log(MZ), SM) / 2 / np.pi - np.outer(lm - np.log(m_s), SUSY) / 2 / np.pi
    best = 99.0, 0, 0
    tot = [(np.array(DB[t]), sum(o[t]), len(o[t])) for t in DB if o.get(t)]
    for e in EPS:
        f = base - sum(b * (k * e - n * UNIT) for b, k, n in tot) / 2 / np.pi
        v = np.abs(f).max(1)
        i = int(v.argmin())
        if v[i] < best[0]:
            best = float(v[i]), round(float(np.exp(-e)), 3), float(XS[i])
    return best


def value(s, o, w):
    """Price of a set (lower is better)."""
    p = 0.0
    for t in ("d", "u", "e", "L", "Q", "W"):
        p += w["pair"] * sum(max(0.0, k - w["easy"]) for k in o.get(t, []))
        p += w.get("miss", 3) * sum(k >= BIG for k in o.get(t, []))
    for t, goal in (("up", (0, 3, 7)), ("down", (3, 5, 7)), ("lepton", (3, 5, 7))):
        x = sorted(o[t])
        p += w["yuk"] * sum(max(0.0, a - b) for a, b in zip(x, goal, strict=True))
        p += w.get("miss", 3) * sum(k >= BIG for k in x)
    p += 2 * max(0.0, o["up"][0] if o["up"] else 9)
    return p + w["force"] * natural(o)[0]


def run(path, out, seconds, seed, mode, *opts):
    w = {"pair": 0.3, "easy": 4.0, "yuk": 0.5, "force": 0.5, "start": "", "temp": 1.5, "h": -1, "keep": 5, "add": 0.5} | dict((a.split("=")[0], a.split("=")[1] if a.startswith("start") else float(a.split("=")[1])) for a in opts)
    d, rng = Data(path), np.random.default_rng(int(seed))
    s = Score(d, None if w["h"] < 0 else int(w["h"]), mode)
    n, t0, end = d.n, time.time(), time.time() + float(seconds)

    late = np.load(mode[6:])["x"] if mode.startswith("delay") else None

    def legal(a):
        if any(a[g].sum() > 1 for g in groups):
            return False
        if mode.startswith("delay"):
            if ((late & ~s.mask(a)) == 0).any():
                return False
            miss, bad = s.flat(a)
            return not miss and not bad
        if mode == "protected":
            if not s.protected(a):
                return False
        elif d.table("H-L", d.even.shape, s.mask(a))[s.h].min() < int(mode):
            return False
        miss, bad = s.flat(a)
        return not miss and not bad

    groups = [g for g in d.same.values() if len(g) > 1]
    a = None
    if w["start"]:
        a = np.zeros(n, bool)
        got = json.load(open(w["start"], encoding="utf8"))  # [[value, [[multiplet, component], ...]], ...]
        for x in got[int(seed) % len(got)][1]:
            a[d.z["vev"].tolist().index(x)] = True
        assert legal(a), "illegal start"
    while a is None and time.time() < end:  # drop vevs until protected, keep D-flat
        b = np.ones(n, bool)
        for g in groups:
            b[g] = False
            b[rng.choice(g)] = True
        y = None
        while b.any() and (s.protected(b) if mode == "protected" else d.table("H-L", d.even.shape, s.mask(b))[s.h].min() >= int(mode)) is False:
            y = rng.normal(size=s.v.shape[1]) if y is None else y
            b[rng.choice(np.flatnonzero(b))] = False
        if legal(b):
            a = b
    if a is None:
        print("no legal start found")
        return
    o = s.orders(a)
    v, best, count, seen = value(s, o, w), [], 0, set()
    print("start", int(a.sum()), round(v, 2), o, round(time.time() - t0), "s", flush=True)
    while time.time() < end:
        b = a.copy()
        for _ in range(rng.choice([1, 2, 3, 4], p=[0.35, 0.35, 0.2, 0.1])):
            i = rng.integers(n)
            b[i] ^= True
            if b[i]:
                for g in groups:
                    if i in g:
                        b[g] = False
                        b[i] = True
        count += 1
        temp = w["temp"] * (0.15 + 0.85 * (0.5 + 0.5 * np.cos(2 * np.pi * (time.time() - t0) / 90)))
        o2 = s.orders(b)
        v2 = value(s, o2, w)
        if v2 > v - temp * np.log(rng.random() + 1e-300) or not legal(b):
            continue
        a, v, o = b, v2, o2
        key = s.mask(a)
        if key not in seen and (not best or v < best[-1][0] or len(best) < w["keep"]):
            seen.add(key)
            best = sorted([*best, (v, int(key), o)], key=lambda z: z[0])[: int(w["keep"])]
    print("evaluations", count, "seconds", round(time.time() - t0))
    with open(out, "a", encoding="utf8") as fo:
        for v, key, o in best:
            on = [k for k in range(n) if key >> k & 1]
            f = {f"{x:.0e}": natural(o, x) for x in (1e3, 1e10)}
            r = {"row": int(d.z["row"]), "mode": mode, "value": round(v, 2), "vevs": len(on), "orders": o, "natural forces (miss, eps, 1/alpha_st)": f, "set": [d.z["vev"][k].tolist() for k in on]}
            fo.write(json.dumps(r, default=float, separators=(",", ":")) + "\n")
            print(json.dumps({k: v for k, v in r.items() if k != "set"}, default=float), flush=True)


if __name__ == "__main__":
    {"export": export, "run": run}[sys.argv[1]](*sys.argv[2:])
