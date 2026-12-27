# ruff: noqa: E501
"""What each protecting character of a det 192 model leaves: masses, Yukawa and proton couplings by selection rules, and D = 0
with every generator.

For a character chi kept by det192_filters_scan.py all Standard Model singlets with phase 0 may have a vev. A coupling with n
vevs is allowed when the exact labels add up to W (modulo the half roots). Rank = largest matching of the allowed entries: an
upper limit of the true rank, so a missing mass is a statement about every vacuum of that character, a present one is not.
Eaten multiplets are taken off. D = 0 is solved with the 22 Cartan charges, all the roots and the Fayet-Iliopoulos term.
Characters are chosen by the Yukawa ranks they allow (best first) and the masses, among those kept by the scan.
Run: PYTHONPATH=<repo>/src:. python FILE DIR SCAN.jsonl OUT.jsonl TRIES_PER_CLASS [i ...]
"""

import json
import pickle
import sys
import time
from collections import Counter
from pathlib import Path

import det192_filters_fields as ff
import det192_filters_scan as fs
import index_audit_break as ib
import index_audit_rank22 as r22
import numpy as np
from det192_filters_fields import KIND, bar
from det192_filters_scan import ONE, D, E, L, Q, U
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

NONE = 99
SALT = np.random.default_rng(192).integers(1, 2**62, 64, dtype=np.uint64) | np.uint64(1)


class Sums:
    """Sums of up to three of the vev labels: {residue mod 3: (hash, least number)}."""

    def __init__(self, g, on):
        self.g = g
        self.t3 = [j for j, m in enumerate(g.div) if m]
        assert [g.div[j] for j in self.t3] == [3]
        a = np.unique(np.array(g.x[on], dtype=np.int64), axis=0)
        self.a = a
        h, r = self.code(a)
        s = [(np.zeros(1, np.uint64), np.zeros(1, int), np.zeros(1, int))]
        for n in (1, 2, 3):
            hh, rr, _ = s[-1]
            s.append(self.uniq((hh[:, None] + h[None]).ravel(), ((rr[:, None] + r[None]) % 3).ravel(), n))
        self.s = {}
        for top in (2, 3):
            hh, rr, nn = (np.concatenate([z[k] for z in s[:top + 1]]) for k in range(3))
            for k in range(3):
                i = np.flatnonzero(rr == k)
                i = i[np.lexsort((nn[i], hh[i]))]
                u, first = np.unique(hh[i], return_index=True)
                self.s[top, k] = u, nn[i][first]

    def code(self, a):
        a = np.asarray(a, dtype=np.int64)
        with np.errstate(over="ignore"):
            f = [j for j in range(a.shape[1]) if j not in self.t3]
            h = (a[:, f].astype(np.uint64) * SALT[f][None]).sum(1, dtype=np.uint64)
        return h, a[:, self.t3[0]] % 3

    @staticmethod
    def uniq(h, r, n):
        _, i = np.unique(h * np.uint64(3) + r.astype(np.uint64), return_index=True)
        return h[i], r[i], np.full(len(i), n)

    def least(self, t, top=3, low=None):
        """Least number of vevs that completes each target label (rows), at most top + low."""
        t = np.asarray(t, dtype=np.int64).reshape(-1, len(self.g.div))
        u, inv = np.unique(t, axis=0, return_inverse=True)
        h, r = self.code(u)
        out = np.full(len(u), NONE)
        for k in range(3):
            b, nb = self.s[low or top, k]
            for k2 in range(3):
                a, na = self.s[top, k2]
                for i in np.flatnonzero((r - k - k2) % 3 == 0):
                    if len(a) > len(b):
                        z, nz, y, ny = b, nb, a, na
                    else:
                        z, nz, y, ny = a, na, b, nb
                    w = h[i] - z
                    j = np.minimum(np.searchsorted(y, w), len(y) - 1)
                    hit = y[j] == w
                    if hit.any():
                        out[i] = min(out[i], (nz[hit] + ny[j[hit]]).min())
        return out[inv.ravel()]

    def never(self, t):
        """True where no number of vevs can do it: outside the cone of the vev charges."""
        f, out = self.g.free, []
        a = np.unique(self.a[:, f], axis=0).astype(float).T
        for x in np.asarray(t, dtype=np.int64).reshape(-1, len(self.g.div)):
            z = linprog(np.ones(a.shape[1]), A_eq=a, b_eq=x[f].astype(float), bounds=(0, None), method="highs")
            out.append(z.status == 2)
        return np.array(out, bool)


def rank(m):
    return int((maximum_bipartite_matching(csr_matrix(m.astype(int)), perm_type="column") >= 0).sum()) if m.any() else 0


class Look:
    def __init__(self, g, phases, charges, orders):
        """phases: function of a label array; charges: phases of the light fields, tuples like (mod 2, mod 3)."""
        self.g, self.q, self.n = g, charges, orders
        self.ph = [tuple(z) for z in phases(g.x)]
        self.w = tuple(phases(np.array([g.w], dtype=object))[0])
        on = [i for i in g.one if not any(self.ph[i])]
        self.on = on
        self.s = Sums(g, on)
        self.wl = np.array(g.w, dtype=np.int64)
        self.x = np.array(g.x, dtype=np.int64)

    def ids(self, t, ph=None):
        i = [k for k, z in enumerate(self.g.type) if z == t and (ph is None or self.ph[k] == ph)]
        return [k for k in i for _ in range(int(self.g.n[k]))]

    def masses(self):
        """{type: [pairs that must be heavy, [without mass up to 1, 2, ... vevs], without mass at any order]}."""
        out, g = {}, self.g
        eat = Counter(g.et)
        for t in sorted({t if t in (Q, U, D, E, L) or t >= bar(t) and bar(t) not in (Q, U, D, E, L) else bar(t) for t in g.type if t != ONE}):
            a, b = self.ids(t), self.ids(bar(t))
            need = len(b) - eat[bar(t)] - (t == L)
            if need <= 0:
                continue
            ua, ub = sorted(set(a)), sorted(set(b))
            tar = (self.wl - self.x[ua][:, None] - self.x[ub][None]).reshape(-1, self.x.shape[1])
            tar[:, self.s.t3] %= 3
            o = self.s.least(tar)
            miss = np.flatnonzero(o == NONE)
            if len(miss):
                nv = self.s.never(tar[miss])
                o[miss[nv]] = 10 * NONE
            o = o.reshape(len(ua), len(ub))[np.ix_([ua.index(k) for k in a], [ub.index(k) for k in b])]
            out[str(KIND.get(t, t))] = [need, [max(0, need - rank(o <= n)) for n in range(self.n + 1)], max(0, need - rank(o <= NONE))]
        return out

    def yukawa(self):
        out, q = {}, self.q
        for nm, a, b, h, hh in (("up", (Q, "Q"), (U, "u"), bar(L), "Hu"), ("down", (Q, "Q"), (D, "d"), L, "Hd"), ("lepton", (L, "L"), (E, "e"), L, "Hd")):
            i, j, k = self.ids(a[0], q[a[1]]), self.ids(b[0], q[b[1]]), sorted(set(self.ids(h, q[hh])))
            ui, uj = sorted(set(i)), sorted(set(j))
            if not (ui and uj and k):
                out[nm] = "no field"
                continue
            t = (self.wl - self.x[ui][:, None, None] - self.x[uj][None, :, None] - self.x[k][None, None]).reshape(-1, self.x.shape[1])
            t[:, self.s.t3] %= 3
            o = self.s.least(t, 2).reshape(len(ui), len(uj), len(k)).min(2)
            o = o[np.ix_([ui.index(z) for z in i], [uj.index(z) for z in j])]
            out[nm] = [min(3, rank(o <= n)) for n in range(5)]
        return out

    def proton(self):
        """Least number of vevs of each operator among fields with the phases of the light ones (heavy partners included)."""
        import itertools
        out, q = {}, self.q
        for nm, f in {"udd": "udd", "QLd": "QLd", "LLe": "LLe", "QQQL": "QQQL", "uude": "uude"}.items():
            c = [sorted(set(self.ids({"Q": Q, "u": U, "d": D, "L": L, "e": E}[z], q[z]))) for z in f]
            if any((sum(q[z][k] for z in f) - self.w[k]) % m for k, m in enumerate(self.mod)):
                out[nm] = "forbidden"
                continue
            rows = {tuple(sorted(z)) for z in itertools.product(*c)}
            t = self.wl - np.array([self.x[list(z)].sum(0) for z in rows])
            t[:, self.s.t3] %= 3
            o = self.s.least(t, 2)
            out[nm] = int(o.min()) if o.min() < NONE else ">4"
        return out


def dflat(f, states, row, tries=4):
    """Least D^2 with every generator, unbroken generators and gap, with vevs in the given states only."""
    p, e = f.p, f.e
    keep = np.zeros(len(p), bool)
    keep[states] = True
    b, _ = f.singlets(row)
    # the kernel is split by the character: project and orthonormalise
    c = b * keep[:, None]
    u, s, _ = np.linalg.svd(c, full_matrices=False)
    assert ((s > 1 - 1e-6) | (s < 1e-6)).all(), "the character does not split the singlets"
    b = u[:, s > .5]
    assert e is f.e
    val, v = f.flat(b, tries=tries)
    n, gap = f.unbroken(v)
    return b.shape[1], float(val), int(n), float(gap)


def run(d, scan, out, per, todo):
    es = ff.entries()
    r22.classes = lambda _, t: {r["class"]: np.array(r["216 h"]) / 216 for r in es if r["lattice"] == t}
    recs = [json.loads(z) for z in open(scan)]
    done = {json.loads(z)["entry"] for z in open(out)} if Path(out).exists() else set()
    for rec in recs:
        i = rec["entry"]
        if i in done or todo and i not in todo:
            continue
        t0 = time.time()
        g = fs.Group(pickle.load((Path(d) / f"{i}.pkl").open("rb")))
        line = {"entry": i, "name": rec["name"], "group": rec["group"], "characters": []}
        r = es[i]
        row = {"type": r["lattice"], "class": r["class"], "levels": [2, 2], "group": r["group"], "colour": r["colour"], "weak": r["weak"], "F": r["F (14 | 8)"]}
        f = ib.Fields("", row)
        looked = []
        for z in pick(rec):
            k, ch = look(g, z)
            looked.append((score(y := k.yukawa()), z, k, ch, y))
        line["characters looked at"] = dict(Counter(z["class"] for _, z, *_ in looked))
        if len(looked) < 2:
            print(i, rec["name"], "no flat character", flush=True)
            continue
        solved = set()
        for z, k, ch, y, m in best(looked, per):
            if (z["class"], z.get("N")) in solved:
                continue
            res = {"class": z["class"], "charges": k.q, "N": z.get("N"), "top": z.get("top"), "singlets on": len(k.on), "U(1) left": z.get("left")}
            res["masses"], res["yukawa"], res["proton"] = m, y, k.proton()
            st = [s for j in k.on for s in g.states[j]]
            res["D"] = dflat(f, st, row)
            if res["D"][1] < 1e-22 and res["D"][2] == 12:
                solved.add((z["class"], z.get("N")))
            res["chi"] = [[p, on, c] for p, on, c in ch]
            line["characters"].append(res)
        line["s"] = round(time.time() - t0, 1)
        with open(out, "a") as o:
            o.write(json.dumps(line) + "\n")
        print(i, rec["name"], [(c["class"], c["top"], c["N"], c["D"], {a: (b[0], b[1][-1], b[2]) for a, b in c["masses"].items() if b[1][-1]}) for c in line["characters"]], line["s"], "s",
              round(ff.memory()), "MB", flush=True)
        ff.guard()


def look(g, z):
    ch = []
    if z["class"].startswith("parity x"):
        ch = [(2, z["on 2"], z["chi 2"]), (3, z["on 3"], z["chi 3"])]
        q = {k: (z["charges 2"][k], z["charges 3"][k]) for k in z["charges 2"]}
    elif z["class"] != "none":
        ch = [(z["p"], z["on"], z["chi"])]
        q = {k: (v,) for k, v in z["charges"].items()}
    else:
        q = {k: () for k in ("w", "Q", "u", "d", "L", "e", "Hu", "Hd")}

    def ph(x):
        return np.array([[int(a) % p for a in x[:, on] @ np.array(c, dtype=object)] for p, on, c in ch], int).reshape(len(ch), len(x)).T
    k = Look(g, ph, q, 6)
    k.mod = [c[0] for c in ch]
    return k, ch


def score(y):
    """Smaller is better: missing ranks of the three Yukawa matrices with up to 4 vevs, then vevs needed for the first up entry."""
    r = [y[k] if isinstance(y[k], list) else [0] * 5 for k in ("up", "down", "lepton")]
    return 9 - sum(z[-1] for z in r), next((n for n, z in enumerate(r[0]) if z), 9), -sum(map(sum, r))


def pick(rec):
    """Characters with D = 0 for the Cartan part: with order 3 those that leave the fewest U(1), for a parity only Y."""
    out = [{"class": "none"}]
    for n in ("kept 6", "kept 3"):
        z = [z for z in rec[n] if z["D"]]
        out += [t for t in z if t["left"] == min(t["left"] for t in z)]
    return out + [z for z in rec["kept 2"] if z["D"] and z["left"] == 1]


def best(looked, per, deep=6):
    """The `deep` best by Yukawa ranks of each class, ordered again with the pairs that stay without mass."""
    by = {}
    for s, z, k, ch, y in looked:
        by.setdefault((z["class"], z.get("N") == 3), []).append((s, -len(k.on), z, k, ch, y))
    for v in by.values():
        w = [(t[0][0] + sum(m[1][-1] for m in ms.values()), *t, ms) for t in sorted(v, key=lambda t: t[:2])[:deep] for ms in [t[3].masses()]]
        for t in sorted(w, key=lambda t: t[:3])[:per]:
            yield t[3:]


if __name__ == "__main__":
    a = sys.argv
    run(a[1], a[2], a[3], int(a[4]), {int(x) for x in a[5:]})
