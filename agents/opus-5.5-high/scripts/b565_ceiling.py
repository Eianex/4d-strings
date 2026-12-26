# ruff: noqa: E501
"""Ceiling for one matter parity per class (b565_classes.py): every even neutral field on, all rules, up to K vevs, generic coefficients (task b565-walk).

Ranks are the largest any set of vevs inside the parity can have up to K vevs. The H_u of the cubic top (rank 1) is taken as the light one: its row, and the Q and u of its
cubic coupling, are left out of the masses. One e pair is eaten by the broken vector with the charges of e. A class falls by (a) a pair without mass, (b) none of the cubic
H_u can be light with the rest massive, (c) up with that H_u, down or leptons with a generic light H_d below rank 3.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CLASSES.json OUT.json K
"""

import json
import sys
import time

import a2cubed_51_check_rules as ru
import a2cubed_alist_ceiling as ce
import a2cubed_filters_all as al
import a2cubed_filters_protect as pr
import numpy as np


class Ceiling(ce.Ceiling):
    def study(self, tops):
        r, ph, lo, m = self.v.ru, self.ph, {}, {}
        for t, (a, b, o) in ce.PAIR.items():
            if r.by.get(a) and r.by.get(b):
                lo[t] = self.low(ru.legs(r, o), 1)
                m[t] = self.fill(lo[t])
                if a == b:
                    m[t] = m[t] + m[t].T
        n = {t: min(z.shape) - (t == "L") - self.eaten.get(t, 0) for t, z in m.items()}
        lack = lambda q, k=99: {t: n[t] - x for t, z in q.items() if (x := min(n[t], ce.rank(np.where(lo2[t] <= k, z, 0)))) < n[t]}  # noqa: E731
        lo2 = lo
        out = {"even fields": len(self.f.ids), "pairs": lack(m), "pairs by order": {k: lack(m, k) for k in range(2, self.k)}}
        lq, lu, lh = ru.legs(r, "Q u H")
        lh = self.cls(lh, ph["Hu"])
        dq, ld, ll = ru.legs(r, "Q d L")
        hd = self.cls(ll, ph["Hd"])
        l1, l2, le = ru.legs(r, "L L e")
        l1, hd2 = self.cls(l1, ph["L"]), self.cls(l2, ph["Hd"])
        hl = ru.legs(r, "H L")
        yu, yd, ye = self.low([lq, lu, lh], 0), self.low([dq, ld, hd], 0), self.low([l1, le, hd2], 0)
        gu, gd, ge = self.fill(yu), self.fill(yd), self.fill(ye)
        h1, h2 = self.rng.normal(size=len(lh)), self.rng.normal(size=len(hd))
        g = lambda t, b: m[t] if t in m else np.zeros((0, len(b)))  # noqa: E731

        def eff(y, a, b):
            return ce.rank(np.block([[y, a.T], [b, np.zeros((len(b), len(a)))]])) - ce.rank(a) - ce.rank(b)
        hm = m["L"][np.ix_([i for i, (k, _) in enumerate(hl[0]) if self.x[k] == -ph["L"] % 2], [j for j, (k, _) in enumerate(hl[1]) if self.x[k] == ph["L"]])]
        cut = lambda y, z, k: np.where(y <= k, z, 0)  # noqa: E731
        out["ranks up, down, lepton with generic Higgs, by order"] = {k: [eff(cut(yu, gu, k) @ h1, g("Q", lq), g("u", lu)), eff(cut(yd, gd, k) @ h2, g("Q", dq), g("d", ld)), eff(cut(ye, ge, k) @ h2, hm, g("e", le))] for k in range(1, self.k + 1)}
        w = [k for k, _ in lh]
        out["tops"] = {}
        for t in tops:
            t = [tuple(z) for z in t]
            iq, iu, ih = [k for k, _ in lq].index(t[0]), [k for k, _ in lu].index(t[1]), [k for k, _ in hl[0]].index(t[2])
            z = {o: np.delete(x, iq, 1) if o == "Q" else np.delete(x, iu, 1) if o == "u" else np.delete(x, ih, 0) if o == "L" else x for o, x in m.items()}
            lo2 = {o: np.delete(x, iq, 1) if o == "Q" else np.delete(x, iu, 1) if o == "u" else np.delete(x, ih, 0) if o == "L" else x for o, x in lo.items()}
            mu = lo["L"][ih][[self.x[k] == ph["Hd"] for k, _ in hl[1]]]
            a = w.index(t[2])
            out["tops"][str(t)] = {"pairs": lack(z), "pairs by order": {k: lack(z, k) for k in range(2, self.k)}, "mu order": int(mu.min()), "mu by H_d": sorted(mu.tolist()), "up rank by order": {k: eff(cut(yu, gu, k)[:, :, a], g("Q", lq), g("u", lu)) for k in range(1, self.k + 1)}}
        nu = [(k, r.neutral[k]) for k in r.by["1"] if self.x[k]]
        lep = self.cls(hl[1], ph["L"])
        hh = next(z for z in hl[0] if z[0] == t[2])
        out["L H_u N by order"] = {k: sum(bool(self.f.terms([a, hh[1], b], k, first=True)) for _, a in lep for _, b in nu) for k in range(4)}
        return out


def main(src, out, k):
    rows = json.loads(open(src, encoding="utf8").read())
    key, k = rows[0]["key"], int(k)
    v = pr.Vac(key)
    eaten = json.loads((ru.DATA / "a2cubed_filters_all.json").read_text())[key]["forces"]["vectors"]
    done = []
    for i, z in enumerate(rows):
        t0 = time.time()
        val, even = al.even(v.c, np.array(z["chi"]), 2)
        s = Ceiling(v, val, even, k, 2, eaten).study(z["tops"])
        s["fallen"] = (["a"] if s["pairs"] else []) + ([] if any(not t["pairs"] for t in s["tops"].values()) else ["b"]) + ([] if min(s["ranks up, down, lepton with generic Higgs, by order"][k][1:]) == 3 and max(t["up rank by order"][k] for t in s["tops"].values()) == 3 else ["c"])
        done.append({**{q: z[q] for q in ("key", "class", "chi", "characters", "W")}, "K": k, **s})
        t = next(iter(s["tops"].values()))
        print(i, "chars", z["characters"], "even", s["even fields"], "FALLEN" if s["fallen"] else "ok", s["fallen"], "pairs", s["pairs"], "| top", t["pairs"], {a: b for a, b in t["pairs by order"].items() if b}, "mu", t["mu by H_d"], "up", list(t["up rank by order"].values()),
              "dn", [q[1] for q in s["ranks up, down, lepton with generic Higgs, by order"].values()], "le", [q[2] for q in s["ranks up, down, lepton with generic Higgs, by order"].values()], "LHN", list(s["L H_u N by order"].values()), f"{time.time() - t0:.0f} s", flush=True)
        with open(out, "w", encoding="utf8") as h:
            h.write("[" + ",\n".join(json.dumps(q, separators=(",", ":"), default=int) for q in done) + "]\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
