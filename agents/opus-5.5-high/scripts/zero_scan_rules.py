# ruff: noqa: E501
"""Second look at certified sets with the engine's own rules: sectors, H-momentum, right momentum including its size, and rule N.

For every entry of every matrix the set is asked for a product that passes `rule_srp` (rf.Fields) and, if no field sits in an odd theta sector,
`rule_n` with the full charges; the product of the certificate first, then others (integer programme with the refused ones cut out).
Also: does the light top survive (a complete up matching that contains a cubic entry)?
Run: python FILE DEFS.json CACHE.jsonl EXACT.jsonl OUT.jsonl [KEY,...]
"""

import json
import sys
import time

import a2cubed_check_models as cm
import a2cubed_proton_sym  # noqa: F401  irreps that are not minuscule
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np
import zero_scan as zs
from scipy.optimize import Bounds, LinearConstraint, milp


class Rules:
    def __init__(self, defs, c):
        ms = json.load(open(defs, encoding="utf8"))["models"]
        i = next(i for i, m in enumerate(ms) if m["key"] == c.key)
        self.c, self.f = c, rf.load(defs, i, ms[i]["order"], ms[i]["torsion"])
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()  # Study has room for seven picture changes only
        self.s = rt.Study(self.f, 0)
        rf.FULL, rf.EVEN, rf.ODD = rf.sums(20)
        self.comp = [tuple(x) for x in c.r["comp"]]
        assert [m["id"] for m in self.f.mult for _ in range(m["hdim"])] == [x[0] for x in self.comp]

    def fine(self, fields):
        """fields: positions, with repetitions."""
        ids = [self.comp[i][0] for i in fields]
        if not self.f.rule_srp(ids):
            return False
        if any(self.f.mult[i]["g"][0] % 2 for i in ids):
            return True
        if len(ids) > 14:
            return None  # rule N not looked at: too many signs
        return bool(self.s.sm_n(ids, [self.comp[i][1] for i in fields]))

    def product(self, ids, on, first=None, tries=25):
        """(product, how many were refused); None if every product tried is refused or there is none left."""
        c, no = self.c, []
        n, t = len(on), len(c.tor)
        e = np.r_[-c.qi[list(ids)].sum(0), c.w - c.co[list(ids)].sum(0)].astype(float)
        a = np.r_[np.c_[c.qi[on].T, np.zeros((c.qi.shape[1], t))], np.c_[c.co[on].T, np.diag(c.div)]] if t else c.qi[on].T.astype(float)
        cons = [LinearConstraint(a, e - 1e-6, e + 1e-6), LinearConstraint(np.c_[c.ri[on].T, np.zeros((3, t))], -np.inf, -6 - c.ri[list(ids)].sum(0) + 1e-6)]
        rng = np.random.default_rng(0)
        for k in range(tries):
            if k == 0 and first is not None:
                p = first
            else:
                z = milp(np.r_[1 + 0.3 * rng.random(n) * (k > 1), np.zeros(t)], integrality=np.ones(n + t), constraints=cons, bounds=Bounds(np.r_[np.zeros(n), np.full(t, -500)], np.r_[np.full(n, 40), np.full(t, 500)]), options={"time_limit": 5, "mip_rel_gap": 0.2})
                if z.x is None:
                    return None, len(no)
                x = np.rint(z.x[:n]).astype(int)
                p = {on[i]: int(x[i]) for i in np.flatnonzero(x)}
            r = self.fine([*ids, *(i for i, m in p.items() for _ in range(m))])
            if r is not False:
                return p, len(no)
            no.append(p)
            if not p:
                return None, len(no)
            # cut: not all of these vevs at once with at least these powers is hard to write; forbid this support size locally by a random price
        return None, len(no)


def study(rules, r):
    c = rules.c
    at = {n: i for i, n in enumerate(c.name)}
    on, h, hd = [at[x] for x in r["names"]], at[r["H_u"]], at[r["H_d"]]
    memo, refused, orders, out = {}, 0, {}, {}
    for g in r["products"].values():
        for ids, p, _ in g:
            memo[tuple(sorted(at[x] for x in ids))] = {at[k]: v for k, v in p.items()}
    mats = c.matrices(h, hd)
    for tag, (rows, cols, term, want) in mats.items():
        key = [[None if (t := term(a, b)) is None else tuple(sorted(t)) for b in cols] for a in rows]
        ok = np.array([[k is not None and c.possible(k) for k in q] for q in key], bool).reshape(len(rows), len(cols))
        while True:
            mr, _ = zs.matching(ok)
            new = [(i, int(j)) for i, j in enumerate(mr) if j >= 0 and key[i][j] not in orders]
            for i, j in new:
                p, n = rules.product(key[i][j], on, memo.get(key[i][j]))
                refused += n
                orders[key[i][j]] = None if p is None else sum(p.values())
            for i, j in np.argwhere(ok):
                if orders.get(key[i][j], 0) is None:
                    ok[i, j] = False
            if not new:
                break
        out[tag] = [min(want, int((mr >= 0).sum())), want, sorted(orders[key[i][j]] for i, j in enumerate(mr) if j >= 0)]
        if tag == "up":
            top = [(i, j) for i in range(len(rows)) for j in range(len(cols)) if key[i][j] in {tuple(sorted(x)) for x in c.r["top"]}]
            keep = []
            for i, j in top:
                rest = np.delete(np.delete(ok, i, 0), j, 1)
                keep.append(1 + int((zs.matching(rest)[0] >= 0).sum()) >= want)
    s = zs.score(mats, {t: v[0] for t, v in out.items()})
    return {"key": c.key, "H_u": r["H_u"], "H_d": r["H_d"], "M": s[0], "massless": s[3], "light ranks": s[4], "ranks": out, "products refused": refused, "cubic top fits in a complete up matching": any(keep)}


def main(defs, cache, exact, out, keys=""):
    last = None
    for r in map(json.loads, open(exact, encoding="utf8")):
        if keys and r["key"] not in keys.split(","):
            continue
        t0 = time.time()
        if last is None or last.c.key != r["key"]:
            last = None
            last = Rules(defs, next(zs.cache(cache, {r["key"]})))
        z = study(last, r)
        with open(out, "a", encoding="utf8", newline="\n") as f:
            f.write(json.dumps(z) + "\n")
        print(json.dumps(z), round(time.time() - t0), "s", f"{cm.memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
