# ruff: noqa: E501
"""Filters F2 to F5 on the three-family models of a2cubed_wide_index.cs (task a2cubed-wide).

F1 is the compiled scan. Here every model goes through the independent engine of a2cubed-check, which counts states.
F2  P = extra multiplets with Standard Model charge, in pairs, minus one Higgs pair; keep P <= 18. The index gives a lower
    bound of P (equal charges of one sector cancel), used to skip models that cannot pass.
F3  exact necessary condition for D = 0 with the Fayet-Iliopoulos term: Standard Model singlets with x >= 0 and
    sum x q = -t (t = sum of all charges), and the charges that can be on leave rank 4 (colour, weak, Y).
F4  cubic Q u H_u: charges add to zero, sectors to one, H-momenta to (-1, -1, -1); some charge state of H_u whose pattern has
    generic rank 1. Coefficients of allowed entries are assumed non-zero.
F5  a hidden non-abelian factor G kept by an F3 set made of G x SM singlets that leaves only SM x G, with
    b_best = 3 h - (matter of G that cannot be paired) > 0. clean: nothing is left unpaired.
Every "yes" and "no" of F3 and F5 is checked with exact fractions (a solution, or a Farkas vector).
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE CASE HITS.jsonl OUT.jsonl [LIMIT]
"""

import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import a2cubed_check_engine as ce
import a2cubed_check_models as cm
import a2cubed_lattices as al
import numpy as np
from a2cubed_check_left import Left
from scipy.optimize import linprog

SMW = {(0, 1, 1, 1), (1, 0, 0, -4), (1, 0, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6)}


def unpack(k):
    return (k >> 16) - 8, ((k >> 12) & 15) - 8, ((k >> 8) & 15) - 8, (k & 255) - 128


def peel(weights):
    """Multiplets (l1, l2, 2T, 6Y) of a weight count."""
    raw, out = Counter(weights), Counter()
    while raw:
        top = max(raw, key=lambda k: (k[0] + k[1], k[2], k[0]))
        n = raw[top]
        assert n > 0 and min(top[:3]) >= 0, (top, n)
        out[top] = n
        for w, c in cm.character(*top[:3]).items():
            k = (*w, top[3])
            raw[k] -= n * c
            assert raw[k] >= 0
            if not raw[k]:
                del raw[k]
    return out


def bar(k):
    return k[1], k[0], k[2], -k[3]


def pairs(cont):
    """(P, {type: number}): vector-like pairs and real multiplets, without one Higgs pair."""
    out = {}
    for k in cont:
        c = bar(k)
        if k == (0, 0, 0, 0) or (c in cont and c > k and c != k):
            continue
        n = cont[k] if c == k else min(cont[k], cont.get(c, 0))
        if n:
            out[k if k in SMW or c not in SMW else c] = n
    if (0, 0, 1, -3) in out:
        out[0, 0, 1, -3] -= 1
    return sum(out.values()), {k: n for k, n in out.items() if n}


def low_pairs(row):
    w = Counter()
    for x in row["left"].split(";"):
        k, n = x.split(":")
        w[unpack(int(k))] += int(n)
    return pairs(peel(w))[0]


def sum_zero(cols, t):
    """x >= 0 with cols x = -t; exact answer ("yes", {j: x_j}) or ("no", y) with y.col >= 0, y.t > 0."""
    m = np.array(cols, float).T
    scale = np.abs(m).max() or 1
    r = linprog(np.zeros(m.shape[1]), A_eq=m / scale, b_eq=-np.array(t, float) / scale, bounds=(0, None), method="highs-ds")
    if r.status == 0:
        sup = [j for j, x in enumerate(r.x) if x > 1e-9]
        x = solve([cols[j] for j in sup], [-v for v in t])
        if x is not None and all(v >= 0 for v in x):
            return "yes", {j: v for j, v in zip(sup, x, strict=True) if v}
    else:
        d = linprog(-np.array(t, float) / scale, A_ub=-m.T / scale, b_ub=np.zeros(m.shape[1]), bounds=(-1, 1), method="highs-ds")
        for den in (1, 2, 3, 4, 6, 8, 12, 24, 60, 120, 360, 2520):
            y = [int(v) for v in np.round(d.x * den)]
            if sum(a * b for a, b in zip(y, t, strict=True)) > 0 and all(
                sum(a * b for a, b in zip(y, c, strict=True)) >= 0 for c in cols
            ):
                return "no", y
    return simplex(cols, [-v for v in t])


def solve(cols, b):
    """Exact solution of sum x_j cols[j] = b for independent columns, or None."""
    m = [[Fr(int(c[i])) for c in cols] + [Fr(int(b[i]))] for i in range(len(b))]
    r = 0
    for c in range(len(cols)):
        p = next((i for i in range(r, len(m)) if m[i][c]), None)
        if p is None:
            return None
        m[r], m[p] = m[p], m[r]
        k = m[r][c]
        m[r] = [v / k for v in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c]:
                k = m[i][c]
                m[i] = [x - k * y for x, y in zip(m[i], m[r], strict=True)]
        r += 1
    return None if any(row[-1] for row in m[r:]) else [row[-1] for row in m[:r]]


def simplex(cols, b):
    """Exact phase-1 simplex (Bland), as in z3xz6_sib_flat.py; used when the floating answer cannot be made exact."""
    m, n = len(b), len(cols)
    sg = [1 if v >= 0 else -1 for v in b]
    t = [[Fr(sg[i] * int(cols[j][i])) for j in range(n)] + [Fr(int(i == k)) for k in range(m)] + [Fr(sg[i] * int(b[i]))] for i in range(m)]
    base = [n + i for i in range(m)]
    cost = [-sum(t[i][j] for i in range(m)) for j in range(n)] + [Fr(0)] * m + [-sum(t[i][-1] for i in range(m))]
    while (j := next((j for j in range(n) if cost[j] < 0), None)) is not None:
        _, _, r = min((t[i][-1] / t[i][j], base[i], i) for i in range(m) if t[i][j] > 0)
        k = t[r][j]
        t[r] = [a / k for a in t[r]]
        for row in [*(t[i] for i in range(m) if i != r), cost]:
            k = row[j]
            if k:
                for q, a in enumerate(t[r]):
                    if a:
                        row[q] -= k * a
        base[r] = j
    if cost[-1] == 0:
        return "yes", {base[i]: t[i][-1] for i in range(m) if base[i] < n and t[i][-1]}
    f = [sg[i] * (cost[n + i] - 1) for i in range(m)]
    assert all(sum(a * int(c) for a, c in zip(f, col, strict=True)) >= 0 for col in cols)
    assert sum(a * int(c) for a, c in zip(f, b, strict=True)) < 0
    return "no", f


class Study:
    def __init__(self, lat, row, order, torsion, R):
        self.h, self.s = (np.array(row[k], float) / 432 for k in "hs")
        self.fr = [np.array(x, float) / 432 for x in row["frame"]]
        self.R = R if order == 0 else R[[1, 0, 2]]
        self.mod = ce.Model(lat, ce.a2cubed_right(), self.R, self.h, self.s, torsion)
        self.sp = cm.Spectrum(self.mod)
        self.cont = cm.content(self.sp, self.fr)
        self.lat = lat

    def three(self):
        n = cm.net(self.cont)
        return set(n) == SMW and set(n.values()) in ({3}, {-3})

    def flip(self):
        return cm.net(self.cont)[0, 1, 1, 1] < 0

    # ------------------------------------------------------------ charges
    def prepare(self):
        sp, lat = self.sp, self.lat
        a, b, w, f = self.fr
        self.y = f - (4 * a + 2 * b) / 3 - w
        self.keys = list(sp.chiral)
        self.q = np.array(self.keys, float) / ce.U
        self.n = np.array([sp.chiral[k] for k in self.keys])
        self.sm = np.stack([lat.ip(self.q, v) for v in (a, b, w, self.y)], 1)
        basis = np.round(6 * lat.I).astype(int).astype(object)
        self.x = np.array(self.keys, dtype=object) @ sp.gram @ basis.T
        self.t = [int(v) for v in self.n.astype(object) @ self.x]
        self.chol = np.linalg.cholesky(lat.gram)
        self.roots = cm.factors(sp)[1]
        have = sp.chiral
        self.single = []
        for i in np.flatnonzero(np.abs(self.sm).max(1) < 1e-6):
            n = have[self.keys[i]]
            for r in (a, b, w):  # weight zero of an octet or a triplet
                n -= have.get(tuple(int(v) for v in np.round((self.q[i] + r) * ce.U)), 0)
            if n > 0 and any(self.keys[i]):
                self.single.append(int(i))
        self.hidden = self.factors()

    def factors(self):
        """Hidden simple factors: root rows, and whether they carry Standard Model charge."""
        r = self.roots
        ip = self.lat.ip(r, r)
        left, out = set(range(len(r))), []
        while left:
            g = [left.pop()]
            for i in g:
                near = {j for j in left if abs(ip[i, j]) > 1e-6}
                left -= near
                g += near
            x = r[g]
            touch = np.abs(np.stack([self.lat.ip(x, v) for v in (*self.fr[:3], self.y)])).max() > 1e-6
            nn = np.einsum("ni,ij,nj->n", x, self.lat.gram, x)
            rk = int(np.linalg.matrix_rank(x, tol=1e-6))
            if not touch:
                out.append({"roots": x, "rank": rk, "long": float(nn.max()), "short": int((nn < nn.max() - 1e-6).sum())})
        return out

    def rank_left(self, idx):
        v = self.q[idx] @ self.chol
        k = np.abs(self.lat.ip(self.roots, self.q[idx])).max(1, initial=0) < 1e-6
        return self.lat.r - int(np.linalg.matrix_rank(v, tol=1e-6)) if len(idx) else self.lat.r, int(k.sum())

    # ------------------------------------------------------------ F3
    def flat(self, idx):
        """Largest set of the singlets idx that can be on together with the Cartan D = 0, exact."""
        if not any(self.t):
            return {"flat": True, "no anomalous U(1)": True, "on": idx, "left": self.rank_left(idx)}
        if not idx:
            return {"flat": False, "reason": "no singlets"}
        cols = [[int(v) for v in self.x[i]] for i in idx]
        ans, x = sum_zero(cols, self.t)
        if ans == "no":
            return {"flat": False, "Farkas": [str(v) for v in x]}
        assert all(sum(v * cols[j][k] for j, v in x.items()) == -self.t[k] for k in range(len(self.t)))
        on, m = set(x), np.array(cols, float).T
        scale = np.abs(m).max()
        full = self.rank_left(idx)
        for j in range(len(idx)):  # enlarge the support until the rank cannot fall further
            if j in on:
                continue
            if self.rank_left([idx[k] for k in on]) == full:
                break
            c = np.zeros(len(idx) + 1)
            c[j] = -1
            # homogeneous form: cols x + s t = 0, so that directions at infinity count; x_j <= 1
            a = np.hstack([m, np.array(self.t, float)[:, None]]) / scale
            r = linprog(c, A_eq=a, b_eq=np.zeros(len(a)), bounds=[(0, 1)] * len(c), method="highs-ds")
            if r.status == 0 and r.x[j] > 1e-7:
                on |= {k for k in range(len(idx)) if r.x[k] > 1e-7}
        sel = [idx[k] for k in sorted(on)]
        return {"flat": True, "on": sel, "left": self.rank_left(sel), "exact point": {str(idx[j]): str(v) for j, v in x.items()},
                "exact point satisfies": "Cartan D = 0 only"}

    # ------------------------------------------------------------ F5
    def hidden_test(self, g):
        r = g["roots"]
        n = self.lat.ip(self.q, r)
        keep = [i for i in self.single if np.abs(n[i]).max() < 1e-6]
        res = self.flat(keep)
        coroot = 2 / g["long"]
        # matter: sum of T over all fields = (1/2) sum (q.alpha_long^vee)^2 / 2 ... with alpha a long root
        a = r[np.argmax(np.einsum("ni,ij,nj->n", r, self.lat.gram, r))]
        lab = np.round(self.lat.ip(self.q, a) * coroot).astype(int)
        tot = Fr(int((self.n * lab * lab).sum()), 4)
        dim = len(r) + g["rank"]
        nl = np.round(self.lat.ip(r, a) * coroot).astype(int)
        dual = Fr(int((nl * nl).sum()), 4)  # T(adjoint) = dual Coxeter number
        # chiral part: weight count under G x SM against its conjugate
        pos = r @ np.random.default_rng(0).normal(size=22) > 0
        del pos
        cnt = Counter()
        for i in range(len(self.q)):
            if np.abs(n[i]).max() > 1e-6:
                k = tuple(np.round(coroot * n[i]).astype(int)), tuple(np.round(6 * self.sm[i]).astype(int))
                cnt[k] += int(self.n[i])
        chir = Fr(0)
        for (w, s), k in cnt.items():
            c = cnt.get((tuple(-v for v in w), tuple(-v for v in s)), 0)
            extra = max(k - c, 0)
            if not any(s) and extra == 0 and g["rank"] == 1 and abs(w[0]) == 1:
                extra = k % 2  # neutral SU(2) doublets: an odd one stays
            j = int(np.argmin(np.abs(r - a).max(1)))
            chir += Fr(extra * w[j] * w[j], 4)
        out = {
            "factor (rank, roots, level)": [g["rank"], len(r), round(2 / g["long"])], "dim": dim, "sum T": str(tot),
            "b all": str(3 * dual - tot), "b best": str(3 * dual - chir), "clean": chir == 0,
            "flat set keeps it": res["flat"],
        }  # fmt: skip
        ok = False
        if res["flat"]:
            left = res["left"]
            out["left (rank, roots)"] = list(left)
            # what stays: SM (rank 4, 8 roots) x G, nothing else
            ok = left[0] == 4 + g["rank"] and left[1] == 8 + len(r) and 3 * dual - chir > 0
            out["vevs allowed"] = len(res["on"])
        out["passes"] = bool(ok)
        return out

    def two_hidden(self, i, j):
        """Can both factors stay together?"""
        n = np.hstack([self.lat.ip(self.q, self.hidden[k]["roots"]) for k in (i, j)])
        res = self.flat([k for k in self.single if np.abs(n[k]).max() < 1e-6])
        if not res["flat"]:
            return False
        want = 4 + self.hidden[i]["rank"] + self.hidden[j]["rank"], 8 + len(self.hidden[i]["roots"]) + len(self.hidden[j]["roots"])
        return tuple(res["left"]) == want

    # ------------------------------------------------------------ F4
    def fields(self):
        """{kind: [(sector, H-momentum, charge)]} of the left-handed Q, u, H_u, all colour and weak weights at the top."""
        a, b, w, _ = self.fr
        flip = self.flip()
        want = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (0, 0, 1, 3): "H"}
        got = {"Q": [], "u": [], "H": []}
        for g, (st, _) in self.sp.spectrum.items():
            for (q, r), n in st.items():
                if r[0] != -3:
                    continue
                v = np.array(q, float) / ce.U
                l1, l2, t = (2 * self.lat.ip(v, z) for z in (a, b, w))
                y = 6 * self.lat.ip(v, self.y)
                k = tuple(int(round(z)) for z in (l1, l2, t, y))
                for (p1, p2, pt, py), name in want.items():
                    kk = (p2, p1, pt, -py) if flip else (p1, p2, pt, py)
                    if k == kk:
                        c = v - (2 * l1 + l2) / 3 * a - (l1 + 2 * l2) / 3 * b - t * w / 2 * self.lat.ip(w, w) ** -1
                        assert np.abs(self.lat.ip(np.array([a, b, w]), c)).max() < 1e-5
                        got[name] += [(g, tuple(x - 3 for x in r[1:]), c)] * n
        return got

    def top(self):
        """One entry per charge state of H_u: (rank, allowed pairs). For mirror families every sign flips together,
        so the same sum rule holds for the left-handed fields."""
        f = self.fields()
        res = Counter()
        heavy = []
        for g, r, c in f["H"]:
            pat = np.zeros((len(f["Q"]), len(f["u"])), bool)
            for i, (g1, r1, c1) in enumerate(f["Q"]):
                for j, (g2, r2, c2) in enumerate(f["u"]):
                    pat[i, j] = (
                        (g[0] + g1[0] + g2[0]) % 6 == 0
                        and (g[1] + g1[1] + g2[1]) % 3 == 0
                        and all(x + y + z == -6 for x, y, z in zip(r, r1, r2, strict=True))
                        and np.abs(c + c1 + c2).max() < 1e-5
                    )
            k = matching(pat)
            res[k] += 1
            if k:
                heavy.append([list(g), k, int(pat.sum())])
        return {"Q, u, H_u": [len(f[k]) for k in "QuH"], "H_u by rank": {str(k): v for k, v in sorted(res.items())}, "coupled H_u (sector, rank, entries)": heavy}


def matching(m):
    match = {}

    def go(i, seen):
        for j in np.flatnonzero(m[i]):
            if j not in seen:
                seen.add(j)
                if j not in match or go(match[j], seen):
                    match[j] = i
                    return True
        return False

    return sum(go(i, set()) for i in range(len(m)))


def index_like(sp):
    """Charge by charge and sector net numbers, as an index sees them."""
    out = Counter()
    for g, st in sp.sector_of.items():
        inv = sp.sector_of.get((-g[0] % 6, -g[1] % 3), {})
        out += Counter(st) - Counter({tuple(-x for x in q): n for q, n in inv.items()})
    return out


def find(lat, row, R):
    """The engine's (order of the planes, torsion) whose net content by sector equals that of the index.

    In the sectors without nu the index keeps the whole momentum p, not its projection on I: two momenta with one charge and
    opposite net numbers are kept apart there and cancel in index_like. Such a surplus is accepted (after the exact matches
    fail) only if it is one of conjugate pairs made of charges that the engine has with both chiralities in one sector, and the
    engine's content contains the content of the index."""
    loose = None
    want = Counter()
    for x in row["left"].split(";"):
        k, n = x.split(":")
        want[unpack(int(k))] += int(n)
    want = Counter({k: n for k, n in want.items() if any(k)})
    conj = Counter({tuple(-t for t in k): n for k, n in want.items()})
    for order in (0, 1):
        for tor in range(3):
            st = Study(lat, row, order, tor, R)
            if not st.three():
                continue
            t = index_like(st.sp)
            q = np.array(list(t), float) / ce.U
            lab = [2 * lat.ip(q, x) for x in st.fr[:3]]
            y = 6 * lat.ip(q, st.fr[3]) - 4 * lab[0] - 2 * lab[1] - 3 * lab[2]
            c = Counter()
            for k, n in zip(np.round(np.stack([*lab, y], 1)).astype(int).tolist(), t.values(), strict=True):
                if any(k):
                    c[tuple(k)] += n
            if c in (want, conj):
                return st, order, tor
            if loose is None and any(surplus(st, c, w) for w in (want, conj)):
                loose = st, order, tor
    return loose or (None, None, None)


def surplus(st, c, want):
    d = want - c
    if c - want or any(d[k] != d[tuple(-x for x in k)] for k in d):
        return False
    both, full = Counter(), Counter()
    for g, t in st.sp.sector_of.items():
        inv = st.sp.sector_of.get((-g[0] % 6, -g[1] % 3), {})
        for q, n in t.items():
            v = np.array(q, float) / ce.U
            k = [2 * st.lat.ip(v, x) for x in st.fr[:3]]
            k = tuple(int(round(x)) for x in (*k, 6 * st.lat.ip(v, st.fr[3]) - 4 * k[0] - 2 * k[1] - 3 * k[2]))
            full[k] += n
            both[k] += min(n, inv.get(tuple(-x for x in q), 0))
    return all(n <= both[k] for k, n in d.items()) and all(full[k] >= n for k, n in want.items())


def test(st):
    st.prepare()
    p, kinds = pairs(st.cont)
    out = {"P": p, "extra pairs": {str(k): n for k, n in sorted(kinds.items())}, "rank": st.lat.r,
           "chiral multiplet components": int(st.n.sum()), "Standard Model singlet charges": len(st.single)}  # fmt: skip
    touch = np.abs(np.stack([st.lat.ip(st.roots, v) for v in (*st.fr[:3], st.y)])).max(0) > 1e-6
    out["roots with SM charge beyond the SM"] = int(touch.sum()) - 8
    f3 = st.flat(st.single)
    out["F3"] = {k: v for k, v in f3.items() if k not in ("on",)}
    out["F3 passes"] = bool(f3["flat"] and tuple(f3["left"]) == (4, 8))
    top = st.top()
    out["F4"], out["F4 passes"] = top, "1" in top["H_u by rank"]
    out["F5"] = [st.hidden_test(g) for g in st.hidden]
    good = [i for i, x in enumerate(out["F5"]) if x["passes"]]
    out["F5 passes"] = bool(good)
    clean = [i for i in good if out["F5"][i]["clean"]]
    out["clean hidden groups"] = min(2, len(clean))
    if len(good) > 1:
        out["two together"] = [[i, j] for a, i in enumerate(good) for j in good[a + 1 :] if st.two_hidden(i, j)]
    return out


def main(case, hits, out, limit=18):
    base = list(al.cases().values())[int(case)]
    lat = Left(base.kinds, base.code.tolist(), base.perm, base.sign)
    R = cm.glue_vectors(lat)
    rows = [json.loads(x) for x in open(hits, encoding="utf8")]
    dist = Counter()
    todo = []
    for row in rows:
        row["P low"] = low_pairs(row)
        dist[row["P low"]] += 1
        if row["P low"] <= int(limit):
            todo.append(row)
    print(case, "contents", len(rows), "lower bound of P:", dict(sorted(dist.items())), "to test", len(todo), flush=True)
    old = [json.loads(x) for x in open(out, encoding="utf8")] if Path(out).exists() else []
    seen = {r["key"] for r in old if r["reproduced"]}
    stat, t0 = Counter(), time.time()
    for row in sorted(todo, key=lambda r: (r["P low"], r["key"])):
        if row["key"] in seen:
            continue
        st, order, tor = find(lat, row, R)
        if st is None:
            stat["NOT REPRODUCED"] += 1
            rec = {"key": row["key"], "case": int(case), "reproduced": False}
        else:
            rec = {"key": row["key"], "case": int(case), "reproduced": True, "order": order, "torsion": tor, "N": str(st.sp.susy), **test(st)}
            stat["reproduced"] += 1
            if rec["P"] <= int(limit):
                stat["F2"] += 1
                stat["F2, " + " ".join(k for k in ("F3", "F4", "F5") if rec[k + " passes"])] += 1
        rec["definition"] = {k: row[k] for k in ("times", "kappa", "group", "h", "s", "frame")}
        with open(out, "a", encoding="utf8", newline="\n") as fo:
            fo.write(json.dumps(rec, default=lambda v: v.item()) + "\n")
    print(case, dict(stat), f"{time.time() - t0:.0f} s {al.memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
