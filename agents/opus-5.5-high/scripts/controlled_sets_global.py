# ruff: noqa: E501
r"""The same programme without choosing an R symmetry first: any set of neutral fields of a content (task controlled-sets, part 2, step 3).

Conditions: F of every neutral field, on or off, under the rule of controlled_sets_support.py; D = 0 (Cartan); the H_u of one top coupling (cubic or with one vev) has no mass product with any L up to K vevs and leaves the
matching; every other pair may weigh with at most K vevs.  The bound of the solver on the number of pairs is then a statement about every set of the content (to the degree of W and the vevs used).
Products of higher degree are added lazily (F to degree TOP, mu to TOP - 2 vevs).
Run: python FILE LABELS.pkl KEY OUT.jsonl K T TOP LOW SECONDS [LAZY SECONDS]
"""

import json
import sys
import time

import controlled_sets_support as cs


class Global(cs.Search):
    def setup_all(self, first=5):
        ct, t0 = self.ct, time.time()
        self.on = list(range(len(ct.neu)))
        self.f = [int(j) for j in ct.neu]
        self.eq = {}
        c = self.c
        for j in self.f:
            for k in range(2, first):
                for r in c.terms([j], k):
                    self.eq[j, tuple(int(x) for x in r)] = k + 1
        c.tab.clear()
        self.mass = self.tb.mass
        self.strict = True
        print("  products of F to degree", first, len(self.eq), f"{time.time() - t0:.0f} s", flush=True)
        self.base = dict(self.eq)

    def higgs(self, h, extra=()):
        """Take the component h as light H_u: rules that forbid its mass products are added as products of a field of their own."""
        name = self.c.name
        self.eq = dict(self.base)
        i = self.ct.blocks["L"][0].index(h)
        for (a, b), v in self.tb.mass["L"][3].items():
            if a == i:
                for _n, _, r in v:
                    if not r:
                        return False
                    self.eq[("mu", b), tuple(r)] = 0              # degree 0: never balanced
        self.h = h
        self.tops = [next((name[q], name[u], name[z], n) for q, u, z, n, _ in self.tb.top if z == h)]
        for k, v in extra:
            self.eq[k] = v
        return True

    def broken(self, s, low, top):
        bad, full = super().broken(s, low, top)
        if bad:
            return bad, full
        c = self.c
        keep, tab = c.v, c.tab
        c.v, c.tab = [keep[i] for i in s], {}
        for b, l_ in enumerate(self.ct.blocks["L"][1]):
            for k in range(self.most + 1, top - 1):
                for r in c.terms([self.h, l_], k):
                    q = ("mu", b), tuple(int(s[i]) for i in r)
                    if q not in self.eq:
                        bad.append((*q, 0))
        c.v, c.tab = keep, tab
        return bad, full


def main(labels, key, out, k, t, top, low, seconds, lazy=0):
    s = Global(labels, int(k))
    s.setup_all()
    want = sum(max(a - e - (q == "L"), 0) for q, (a, _, e, _) in s.mass.items())
    nm = [s.c.name[j] for j in s.ct.neu]
    for h in dict.fromkeys(z[2] for z in sorted(s.tb.top, key=lambda z: z[3])):
        t0 = time.time()
        o = {"key": key, "H_u": s.c.name[h], "low": int(low), "K": int(k), "T": float(t), "wanted": want}
        if not s.higgs(h):
            o["result"] = "mu without any vev"
        else:
            r = s.solve(int(low), float(t), slack=99, seconds=float(seconds))
            o["result"] = {0: "optimal", 1: "time", 2: "no set at all"}.get(s.status, str(s.status))
            if r:
                o |= {"pairs, W to degree 5": sum(map(len, r[2].values())), "bound": round(-r[3][1] / 4.6, 2), "vevs of the masses": r[2], "fields on": len(r[0])}
                if float(lazy):
                    st, q, n = s.lazy(int(low), int(top), float(t), float(lazy), slack=99)
                    o |= {"lazy": st, "rounds": n}
                    if q:
                        o |= {"pairs": sum(map(len, q[2].values())), "bound of it": round(-q[3][1] / 4.6, 2), "vevs": q[2], "on": [nm[z] for z in q[0]], "size": [float(x) for x, z in zip(q[1], s.on, strict=True) if z in set(q[0])],
                              "F terms": {s.c.name[j]: [z[0] for z in v] for j, v in q[4].items()}, "U(1) left": s.ct.leftover(q[0]), "tops": s.tops}
        o["seconds"] = round(time.time() - t0)
        with open(out, "a") as f:
            f.write(json.dumps(o) + "\n")
        print("  ", {z: v for z, v in o.items() if z not in ("on", "size", "F terms")}, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
