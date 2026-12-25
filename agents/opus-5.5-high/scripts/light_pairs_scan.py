# ruff: noqa: E501
"""Exact order-3 characters that forbid mu in the a2cubed models, with the light pairs they leave (task light-pairs, R7423-R7426).

Every character of the label group (charges, sector, momenta) with W neutral (k = 0, "O") or W of order 3 (k = 1, "R"); families may differ.
Massless states: net number per phase after all invariant mass terms; pairs eaten by broken vectors with Standard Model charges are taken off.
Kept if: mu forbidden; three families are left once every light pair is matched to the phase sum that can give it a mass (R: 0; O: that of the Higgs pair);
up, down and lepton matrices of rank 3 allowed. Then proton, light singlet, cubic top, D = 0 with all hidden generators.
Needs the scripts and data of local-other-torsions in PYTHONPATH and definitions made by `other_torsions.py defs`. Stops itself above 200 MB.
Run: python FILE DEFS.json OUT.jsonl [NAME,..]
"""

import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

import a2cubed_51_check_symmetry as sy
import a2cubed_51_neutrinos_models as mo
import a2cubed_51_neutrinos_scan as sc
import a2cubed_check_models as cm
import a2cubed_filters as fl
import a2cubed_filters_all as fa
import a2cubed_filters_second as se
import a2cubed_rank_tests as rt
import numpy as np
import other_torsions as ot

FAM = {"Q": (0, 1, 1, 1), "u": (1, 0, 0, -4), "d": (1, 0, 0, 2), "e": (0, 0, 0, 6), "L": (0, 0, 1, -3)}
CAP = {"Q": 2, "u": 2, "d": 3, "e": 3, "L": 4}   # light pairs of each type, the Higgs pair included in L; any other complex type: none


def bar(t):
    return (t[1], t[0], t[2], -t[3])


def conv(a, b):
    """Phases of the products of two sets of phases (boolean, one row per character)."""
    return np.stack([np.any([a[:, i] & b[:, (q - i) % 3] for i in range(3)], 0) for q in range(3)], 1)


class Group:
    def __init__(self, c):
        self.c, self.cnt = c, Counter()
        pad = [[*map(int, r), *[0] * 11] for r in c.m.f.roots]
        q = sy.Quotient([*c.m.lab.tolist(), sy.W, *pad], mo.trivial())
        fin = [i for i, d in enumerate(q.div) if d]
        free = [i for i, d in enumerate(q.div) if not d]
        assert len(fin) == 1 and q.div[fin[0]] % 3 == 0, q.div
        v = np.array([q.value(x) for x in c.m.lab.tolist()], dtype=object)
        r = np.array([q.value(x) for x in pad], dtype=object)
        self.w = int(q.value(sy.W)[fin[0]]) % 3
        assert self.w
        self.co = np.c_[(v[:, free] % 3).astype(np.int64), (v[:, fin[0]] % 3).astype(np.int64)]
        ro = np.c_[(r[:, free] % 3).astype(np.int64), (r[:, fin[0]] % 3).astype(np.int64)]
        # broken vectors with Standard Model charges: highest weights only
        g = c.m.f.lat.gram
        flip = not np.array_equal(c.y, c.m.sm[:, 3])
        self.vec = {}
        for i, x in enumerate(c.m.f.roots):
            w = [round(2 * float(x @ g @ s) / float(s @ g @ s)) for s in c.m.f.sm]
            y = round(6 * float(x / 432 @ g @ c.m.f.y))
            t = (w[1], w[0], w[2], -y) if flip else (w[0], w[1], w[2], y)
            if min(w) >= 0 and any(t):
                self.vec.setdefault(t, []).append(ro[i])
        self.vec = {t: np.array(z) for t, z in self.vec.items()}
        ty = fa.types(c)
        self.pairs = [(a, ty.get(t, []), ty.get(bar(t), []), CAP[a], self.vec.get(t)) for a, t in FAM.items()]
        self.pairs += [(str(t), ty[t], ty.get(bar(t), []), 0, self.vec.get(t)) for t in ty if t > bar(t) and t not in FAM.values() and bar(t) not in FAM.values()]
        self.pairs.sort(key=lambda z: (len(z[1]) + len(z[2])) / (4 if z[0] == "L" else 1))

    def characters(self, k, block=1 << 13):
        co, w = self.co, k * self.w % 3
        n = co.shape[1] - 1
        step = [co[i] - co[v[0]] for v in self.c.at.values() for i in v[1:]]
        eq = np.unique(np.array([*step, co[self.c.by["Q"][0]]]) % 3, axis=0)
        part = se.solve3(eq[:, :n], -k * eq[:, n] % 3)
        if part is None:
            return
        ns = sc.nullspace(eq[:, :n].tolist(), 3)
        for lo in range(0, 3 ** len(ns), block):
            d = np.array(np.unravel_index(np.arange(lo, min(3 ** len(ns), lo + block)), (3,) * len(ns))).T
            if not k:
                first = np.where(d.any(1), d[np.arange(len(d)), (d != 0).argmax(1)], 0)
                d = d[first == 1]
            yield np.c_[(d @ ns + part) % 3, np.full(len(d), k)], w

    def scan(self, k):
        """Type by type, dropping at once the characters with more light pairs than CAP; at least rank - 4 invariant singlets."""
        c, n_all = self.c, 0
        co = self.co.astype(np.float32).T
        neutral = [i for _, i in c.neutral]
        for chi, w in self.characters(k):
            n_all += len(chi)
            back = (w - np.arange(3)) % 3

            def phases(idx, z):
                return (np.rint(z.astype(np.float32) @ co[:, idx]).astype(np.int16) % 3).astype(np.int8)

            def cnt(idx, z):
                y = phases(idx, z) if len(idx) else np.zeros((len(z), 0), int)
                return np.stack([(y == v).sum(1) for v in range(3)], 1)
            net = {}
            for a, plain, conj, cap, vec in self.pairs:
                z = cnt(plain, chi) - cnt(conj, chi)[:, back]
                if k and vec is not None:                            # a broken vector of phase v eats a field of phase v and its partner of phase -v
                    v = chi @ vec.T % 3
                    for q in range(3):
                        m = (v == q).sum(1)
                        z[:, q] -= m
                        z[:, (w + q) % 3] += m                       # the partner of phase -q sits in the entry w + q
                m = -np.minimum(z, 0).sum(1)
                ok = (m <= cap) & ((m > 0) | (a != "L"))
                chi, net = chi[ok], {b: y[ok] for b, y in net.items()}
                if a in FAM:
                    net[a] = z[ok]
            if len(chi):
                ok = (phases(neutral, chi) == 0).sum(1) >= c.rk - 4
                chi, net = chi[ok], {b: y[ok] for b, y in net.items()}
            if not len(chi):
                continue
            for s in (0,) if w else (1, 2):                          # families left when every light pair has phase sum s
                p = {a: np.maximum(z, 0) + np.minimum(z[:, (np.arange(3) + w - s) % 3], 0) for a, z in net.items()}
                ok = np.all([(z >= 0).all(1) for z in p.values()], 0)
                self.cnt["OR"[k > 0] + " three families"] += int(ok.sum())
                b = {a: z > 0 for a, z in p.items()}
                qqql = conv(conv(b["Q"], b["Q"]), conv(b["Q"], b["L"]))[:, w]
                uude = conv(conv(b["u"], b["u"]), conv(b["d"], b["e"]))[:, w]
                ok &= ~qqql & ~uude
                self.cnt["OR"[k > 0] + " and no QQQL, uude"] += int(ok.sum())
                y = phases(neutral, chi[ok])
                if not k:                                            # light singlet of the phase opposite to that of mu
                    ok[ok] = (y == -s % 3).sum(1) > (y == s).sum(1)
                    self.cnt["O and light S"] += int(ok.sum())
                t = chi[ok]
                x = phases(np.arange(co.shape[1]), t)
                adj = {r: cnt(c.by.get(r, []), t) for r in ("W3", "octet")}
                idx = np.flatnonzero(ok)
                for i, j in enumerate(idx):
                    yield from self.one(t[i], x[i], w, {a: z[j] for a, z in net.items()}, {a: z[i] for a, z in adj.items()}, s)
        self.total = n_all

    def one(self, chi, x, w, net, adj, only):
        """Match the light pairs to phase sum s and test families."""
        for s in (only,):
            fam, light, pair, ok = {}, {}, {}, True
            for a, z in net.items():
                p = np.maximum(z, 0).copy()
                b = {int((w - q) % 3): int(-z[q]) for q in range(3) if z[q] < 0}   # conjugate fields without a mass, by their phase
                pair[a] = []
                for y, m in b.items():
                    p[(s - y) % 3] -= m
                    pair[a] += [((s - y) % 3, y)] * m
                if (p < 0).any() or p.sum() != 3:
                    ok = False
                    break
                fam[a] = [q for q in range(3) for _ in range(p[q])]
                light[a] = len(pair[a])
            if not ok:
                continue
            for r in ("W3", "octet"):
                z, m = adj[r], 0
                for q in range(3):
                    o = (w - q) % 3
                    if q != o and z[q] > z[o]:
                        m += z[q] - z[o]
                        ok &= 2 * q % 3 == s
                light[r] = int(m)
            if not ok:
                continue
            hu, hd = sorted({y for _, y in pair["L"]}), sorted({q for q, _ in pair["L"]})
            rank = lambda a, b, hs: any(all(any((a[i] + b[g[i]] + h) % 3 == w for h in hs) for i in range(3)) for g in itertools.permutations(range(3)))  # noqa: E731
            if not (rank(fam["Q"], fam["u"], hu) and rank(fam["Q"], fam["d"], hd) and rank(fam["L"], fam["e"], hd)):
                continue
            f = lambda *z: any(sum(t) % 3 == w for t in itertools.product(*z))  # noqa: E731
            q, u, d, e, l = (fam[a] for a in "QudeL")  # noqa: E741
            D, Db = [y for _, y in pair["d"]], [t for t, _ in pair["d"]]
            ops = {"udd": f(u, d, d), "QLd": f(q, l, d), "LLe": f(l, l, e), "LHu": f(l, hu), "QQQL": f(q, q, q, l), "uude": f(u, u, d, e), "LLHuHu": f(l, l, hu, hu),
                   "light D": (f(q, q, D) or f(u, e, D)) and (f(q, l, Db) or f(u, d, Db))}
            light["L"] -= 1
            yield {"chi": chi.tolist(), "k": int(bool(w)), "s": s, "w": w, "x": x, "fam": fam, "light": light, "pair": pair, "hu": hu, "hd": hd, "ops": [a for a, y in ops.items() if y]}


def top(c, st_y, r):
    ph = lambda k: int(r["x"][c.top[tuple(k)]])  # noqa: E731
    out = set()
    for h, z in st_y["top"]:
        for a, b, y in z:
            if ph(h) in r["hu"] and ph(a) in r["fam"]["Q"] and ph(b) in r["fam"]["u"]:
                out.add(y)
    return max(out, default=0)


def study(c):
    y = fl.yukawas(rt.Study(c.m.f))
    seen, res = {}, {"counts": {}, "good": {}, "cubic top": y["H_u of rank 1"]}
    if not y["H_u of rank 1"]:
        return res
    g = Group(c)
    res["vectors"] = {str(t): len(z) for t, z in g.vec.items()}
    for k in (0, 1):
        cnt = Counter()
        for r in g.scan(k):
            name = "+".join(f"{n if n > 1 else ''}{a}" for a, n in r["light"].items() if n) or "Higgs only"
            same = all(len(set(v)) == 1 for v in r["fam"].values())
            even = [(a, i) for a, i in c.neutral if not r["x"][i]]
            sing = Counter(int(r["x"][i]) for _, i in c.neutral)
            net = sing[-r["s"] % 3] - sing[r["s"]] if not k else None
            proton = "Z3" if not set(r["ops"]) - {"LLHuHu"} else "with parity" if not {"QQQL", "uude"} & set(r["ops"]) else "no"
            proton += ", light D" * ("light D" in r["ops"])
            key = ["OR"[k], name, "equal families" if same else "families differ", proton]
            cnt[" | ".join(key)] += 1
            if proton[:2] == "no" or (not k and net < 1):
                continue
            key = " | ".join(key)
            cnt[key + " | S"] += 1
            if len(even) < c.rk - 4 or np.linalg.matrix_rank(c.a[[i for _, i in even]], 1e-8) < c.rk - 4:
                continue
            cnt[key + " | S | rank"] += 1
            t = top(c, y, r)
            if not t:
                continue
            cnt[key + " | S | rank | top"] += 1
            sig = (key, tuple(i for _, i in even))
            if sig in seen:
                how = seen[sig]
            else:
                how = "one component" if fa.flat_one(c, even, 20) else "all generators" if len(seen) < 12 and fa.flat_all(c, even) else None
                seen[sig] = how
            if how:
                cnt[key + " | S | rank | top | D = 0"] += 1
                z = res["good"].setdefault(key, [])
                if len(z) < 30:
                    z.append({"chi": r["chi"], "s": r["s"], "w": r["w"], "ops": r["ops"], "pairs": r["pair"], "families": r["fam"], "singlets": dict(sing), "vevs": len(even), "y_t": t, "how": how})
        cnt["all characters"] = g.total
        cnt.update({a: n for a, n in g.cnt.items() if a[0] == "OR"[k]})
        res["counts"]["OR"[k]] = dict(cnt)
    return res


def main(defs, out, names=""):
    d = ot.Models(defs)
    done = {r["key"]: r.get("vectors") for r in map(json.loads, open(out, encoding="utf8"))} if Path(out).exists() else {}
    redo = None
    for k in names.split(",") if names else [m["key"] for m in d.ms]:
        if k in done and (redo is None or not done[k]):
            continue
        ot.wait()
        t0 = time.time()
        try:
            c = d.case(k)[0]
            r = {"key": k, "rank": c.rk, **study(c), "seconds": round(time.time() - t0)}
        except (AssertionError, KeyError, StopIteration, ValueError) as e:
            r = {"key": k, "error": repr(e)[:200]}
        ot.add(out, r)
        print(k, r.get("error") or {a: {n: len(z)} for a, (n, z) in enumerate(r["good"].items())}, r.get("seconds"), "s", f"{cm.memory():.0f} MB", flush=True)


if __name__ == "__main__":
    ot.guard()
    main(*sys.argv[1:])
