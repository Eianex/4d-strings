# ruff: noqa: E501
# isort: skip_file
"""What the complete momentum rule leaves in the best stored sets of vevs of four A2^3 strings (task top-recheck).

Every term is generated again with the second program (top_recheck_second.Rules), under two filters:
  weak      gauge charges, sectors and H-momentum (the one that failed in M26)
  complete  also the whole left and right momentum
Printed per set: F equations with terms by degree of W, mass orders of the extra pairs, orders of the up, down and lepton matrices with the light Higgs
fields. Ranks use one random number per monomial: what charges and momenta allow, not values.
Run: python FILE OUT.json NAME [DEGREE of W] [vevs in a mass]        NAME = 27, 27-26, 27-30, M1, M2, M14
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import top_recheck_second as se
import top_recheck_cubic as tc
import a2cubed_rules as ru

DATA = ru.DATA
KEY = {"27": "27", "27-26": "27", "27-30": "27", "M1": "551D40AD725A", "M2": "0D0A9B9832EE", "M14": "40658D881442"}
PAIRS = {"d": ((1, 0, 0, 2), (-1, 0, 0, -2)), "u": ((1, 0, 0, -4), (-1, 0, 0, 4)), "Q": ((0, 1, 1, 1), (0, -1, -1, -1)), "L": ((0, 0, 1, 3), (0, 0, -1, -3)), "e": ((0, 0, 0, 6), (0, 0, 0, -6))}
YUK = {"up": ((0, 1, 1, 1), (0, -1, 0, -4)), "down": ((0, 1, 1, 1), (0, -1, 0, 2)), "lepton": ((0, 0, 1, -3), (0, 0, 0, 6))}


def support(name):
    if name == "27":
        return json.loads((DATA / "triality_old_sets.json").read_text())[0]["fields"]
    if name.startswith("27-"):
        s = next(x for x in json.loads((DATA / "a2cubed_27_sets.json").read_text())["sets"] if x["vevs"] == int(name[3:]))
        return [f"{a}.{b}" for a, b in s["set"]]
    if name == "M1":
        return json.loads((DATA / "m1_exact_vacuum.json").read_text())["names"]
    if name == "M14":
        return json.loads((DATA / "controlled_sets_exact_facts.json").read_text())["on"]
    return list(json.loads((DATA / "m2_redo_points.jsonl").read_text().splitlines()[0])["x"])


class Set:
    def __init__(self, name):
        self.f, _ = tc.load(KEY[name])
        fl = ru.Fields(model=self.f.mod, frame=self.f.fr)
        self.c = c = se.Rules(KEY[name], Counter(tuple(2 * v for v in x.charge) for x in fl.f))
        assert c.miss == 0
        self.at = defaultdict(list)
        for i, x in enumerate(c.st):
            self.at[x["q"], tuple((6 * (se.D // 2 - np.array(x["r"][1:])) // se.D).tolist())].append(i)
        self.name = {}
        for m in self.f.mult:
            for k in range(len(m["high"])):
                for s in self.states(m, k):
                    if s not in self.name:
                        self.name[s] = f"{m['id']}.{k}"
                        break
        if name == "M2":                                            # the stored points use an older numbering of the multiplets: match by charges
            old = json.loads((DATA / "real_w_second_labels.json").read_text())["labels"]
            here = {tuple(int(x) for x in m["high"][k]): f"{m['id']}.{k}" for m in self.f.mult for k in range(len(m["high"]))}
            new = {here[tuple(z["charges"])]: z["name"] for z in old}
            self.name = {i: new[n] for i, n in self.name.items() if n in new}
        back = {v: k for k, v in self.name.items()}
        self.on = [back[x] for x in support(name)]
        assert not c.c.lab[self.on].any(), "a vev with Standard Model charge"
        rng = np.random.default_rng(1)
        self.h = rng.integers(-(2**62), 2**62, 22)
        with np.errstate(over="ignore"):
            self.w = c.q @ self.h
        self.tab = {0: {0: [()]}}
        self.rng = rng

    def states(self, m, k):
        return self.at[tuple((2 * self.c.sign * m["high"][k]).tolist()), tuple(-x for x in m["rB"])]

    def table(self, n):
        if n not in self.tab:
            i = np.array(list(itertools.combinations_with_replacement(range(len(self.on)), n)), np.int32)
            with np.errstate(over="ignore"):
                s = self.w[np.array(self.on)[i]].sum(1)
            d = defaultdict(list)
            for a, b in zip(s.tolist(), i.tolist(), strict=True):
                d[a].append(tuple(b))
            self.tab[n] = d
        return self.tab[n]

    def terms(self, base, n):
        """[(monomial of n vevs, passes the complete rule)] allowed by the weak filter with the states `base`."""
        with np.errstate(over="ignore"):
            goal = int(-self.w[list(base)].sum()) if base else 0
        wrap = lambda x: (x + 2**63) % 2**64 - 2**63  # noqa: E731
        a, b = self.table(n // 2), self.table(n - n // 2)
        out = {}
        for s, x in a.items():
            for y in b.get(wrap(wrap(goal) - s), ()):
                for z in x:
                    t = tuple(sorted(z + y))
                    if t not in out:
                        ids = (*base, *(self.on[i] for i in t))
                        out[t] = self.c.term(ids, True) and (2 if self.c.term(ids) else 1)
        return {t: v for t, v in out.items() if v}

    def equations(self, deg):
        lab, res = self.c.c.lab, {"weak": {}, "complete": {}}
        self.first = {}
        for i in range(len(self.c.st)):
            if lab[i].any() or i not in self.name:                    # zero weights of octets and weak triplets have no name
                continue
            n = {k: self.terms((i,), k - 1) for k in range(3, deg + 1)}
            for f, least in (("weak", 1), ("complete", 2)):
                z = {k: sum(v >= least for v in t.values()) for k, t in n.items()}
                if any(z.values()):
                    res[f][self.name[i]] = {k: v for k, v in z.items() if v}
            good = [[k, " ".join(self.name[self.on[j]] for j in t)] for k, v in n.items() for t, x in v.items() if x == 2]
            if good:
                self.first[self.name[i]] = good[:4]
        return res

    def matrix(self, rows, cols, extra, most, least):
        """[matrix with every term of at most k vevs, k = 0..most]; extra = [(state, amplitude)] of the Higgs field, or [] for a mass."""
        s = self.c.c.sign
        lab = self.c.c.lab.tolist()
        A = [i for i, x in enumerate(lab) if x == [s * v for v in rows]]
        B = [i for i, x in enumerate(lab) if x == [s * v for v in cols]]
        out, m = [], np.zeros((len(A), len(B)))
        for k in range(most + 1):
            if not extra and k == 0:
                out.append(m.copy())
                continue
            for a, i in enumerate(A):
                for b, j in enumerate(B):
                    for h, z in extra or [(None, 1.0)]:
                        base = (i, j) if h is None else (i, j, h)
                        key = (tuple(sorted(base)), k)
                        if key not in self.memo:
                            t = self.terms(base, k)
                            self.memo[key] = {u: (v, float(self.rng.uniform(0.5, 1.5) * self.rng.choice((1, -1)))) for u, v in t.items()}
                        m[a, b] += z * sum(self.size**k * r for v, r in self.memo[key].values() if v >= least)
            out.append(m.copy())
        return A, B, out

    def physics(self, most, least):
        self.size, res = 0.2, {}
        hs = [i for i, x in enumerate(self.c.c.lab.tolist()) if x == [self.c.c.sign * v for v in tc.LAB["H"]]]
        high = [i for i, x in enumerate(self.c.c.lab.tolist()) if x == [self.c.c.sign * v for v in PAIRS["L"][0]]]
        same = [(tuple((self.c.q[h] - self.c.q[i]).tolist()), i, h) for h in hs for i in high if self.c.st[h]["r"] == self.c.st[i]["r"]]
        root = Counter(x[0] for x in same).most_common(1)[0][0]    # the weak root: the same difference for every doublet
        for q, i, h in same:
            if q == root:
                if h in self.name:                                 # the named component is the lower one: give both the same name
                    self.name.setdefault(i, self.name[h])
                self.name.setdefault(h, self.name.get(i, f"#{i}") + " (lower)")
        rank = lambda m: int((np.linalg.svd(m, compute_uv=False) > 1e-9).sum()) if m.size else 0  # noqa: E731
        light = {}
        for n, (a, b) in PAIRS.items():
            A, B, ms = self.matrix(a, b, [], most, least)
            res[n] = {"fields": [len(A), len(B)], "rank by number of vevs": [rank(m) for m in ms]}
            if n == "L":
                u, sv, vh = np.linalg.svd(ms[-1])
                k = int((sv > 1e-9).sum())
                light = {"H_u": [list(zip(A, u[:, i], strict=True)) for i in range(k, len(A))]}
                res["light H_u"] = [{self.name.get(i, f"#{i}"): round(float(z**2), 4) for i, z in v if z * z > 1e-3} for v in light["H_u"]]
                # a mass term of the last light doublet appears with more vevs: the one lost last stands for the light one
        up = {}
        for h in hs:
            _, _, ms = self.matrix(*YUK["up"], [(h, 1.0)], min(most, 5), least)
            up[self.name.get(h, str(h))] = [rank(m) for m in ms]
        res["up rank by H_u and number of vevs"] = up
        return res


def main(out, name, deg="7", most="6"):
    t0 = time.time()
    s = Set(name)
    r = {"vevs": len(s.on), "states without a name": len(s.c.st) - len(s.name)}
    eq = s.equations(int(deg))
    for f, z in eq.items():
        r[f"F equations with terms, {f}"] = z
        r[f"number of equations, terms by degree, {f}"] = [len(z), dict(sum((Counter(v) for v in z.values()), Counter()))]
    r["first terms, complete"] = s.first
    r["W with every field on, terms by degree (weak, complete)"] = {k: [len(t), sum(v == 2 for v in t.values())] for k in range(3, int(deg) + 1) for t in [s.terms((), k)]}
    print(name, json.dumps({k: v for k, v in r.items() if "number" in k or "W with" in k or k in ("vevs", "states without a name")}), f"{time.time() - t0:.0f} s", flush=True)
    for f, least in (("weak", 1), ("complete", 2)):
        s.memo = {}
        s.rng = np.random.default_rng(2)
        r[f"masses, {f}"] = s.physics(int(most), least)
        print(name, f, json.dumps(r[f"masses, {f}"], default=str), f"{time.time() - t0:.0f} s", flush=True)
    p = Path(out)
    d = json.loads(p.read_text()) if p.exists() else {}
    d[name] = r
    p.write_text(json.dumps(d, indent=1, default=lambda x: x.item()) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
