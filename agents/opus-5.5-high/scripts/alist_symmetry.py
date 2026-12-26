# ruff: noqa: E501
"""Protecting Z3s of a wide content, and which hidden groups can stay unbroken with them (task alist-hidden, points 1 and 3).

All order-3 characters with W neutral that are baryon triality or B + L - 2Y on three equal light families (tests of a2cubed_proton_sym.py, scan of
wide_proton_scan.py), grouped by kind, number of invariant neutral components and D = 0 (Cartan part, Fayet-Iliopoulos included).
Kept groups H: every product of regular SU(2) and SU(3) subgroups of the hidden factors (diagonal and SO(3) embeddings not included). For each character trivial on the
roots of H: D-flat set of invariant singlets of H, one component of each multiplet, with exact |v|^2, that leaves only the Standard Model x H; the matter of H that
cannot pair under SM x H x Z3 (net numbers: necessary conditions only).
Run: python FILE DEFS.json OUT.json
"""

import itertools
import json
import sys
import time
from collections import Counter

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np
import wide_proton_scan as ws
import wide_proton_six as wx
from b8_thresholds import guard


class Sub:
    """H = product of A1 / A2 given by simple roots [[r], [r, s], ...]; tools restricted to singlets of H."""

    def __init__(self, g, simple):
        self.g, f, self.simple = g, g.f, simple
        self.pos = [p for s in simple for p in (s if len(s) == 1 else [*s, s[0] + s[1]])]
        self.have = {i: {tuple(x) for x in m["high"].tolist()} for i, m in enumerate(f.mult)}
        self.lab = {}
        hi = np.array([f.mult[i]["high"][h] for i, h in g.comp])
        ip = np.array([[round(float(2 * f.lat.ip(q, r) / f.lat.ip(r, r))) for s in simple for r in s] for q in hi])
        for i, (m, _) in enumerate(g.comp):  # highest weights of H, with their labels
            if not any(tuple((hi[i] + r).tolist()) in self.have[m] for r in self.pos):
                self.lab[i] = tuple(int(v) for v in ip[i])
        self.single = [p for p, i in enumerate(g.s) if self.lab.get(i) is not None and not any(self.lab[i])]
        x = np.vstack([g.high[g.s][self.single], np.array(f.t, float)]).astype(float) / rf.en.U
        self.need = int(np.linalg.matrix_rank(x, tol=1e-7))
        self.step = [g_root(g, r) for s in simple for r in s]

    def flat(self, on):
        g = self.g
        a, n = g.A[:, on], len(on)
        if n < self.need or np.linalg.matrix_rank(a, tol=1e-7) < self.need:
            return None
        z = ps.linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a, a, -g.b], b_eq=np.zeros(len(a)), bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
        if z.status:
            return None
        p = [i for i, y in zip(on, z.x[:n], strict=True) if y > 1e-6]
        return p if p and np.linalg.matrix_rank(g.A[:, p], tol=1e-7) == self.need else None

    def search(self, on, tries=20):
        rng, best = np.random.default_rng(0), None
        for _ in range(tries):
            s = self.flat(pv.choose(self.g, on, rng))
            if s and pv.roots_left(self.g, s) == 2 * len(self.pos) and (best is None or len(s) > len(best)):
                best = s
        return best

    def conj(self, lab):
        out, k = [], 0
        for s in self.simple:
            out += lab[k : k + len(s)][::-1]
            k += len(s)
        return tuple(out)

    def rest(self, chi):
        """{(labels of H, type, phase): net number left}. W is neutral. Broken vectors eat a pair with both signs, so net numbers do not change."""
        g, out, real = self.g, Counter(), Counter()
        for i, lab in self.lab.items():
            if not any(lab):
                continue
            t, ph = g.type[i], int(np.dot(g.co[i], chi)) % 3
            me, you = (lab, t, ph), (self.conj(lab), ps.bar(t), -ph % 3)
            if me == you:
                real[me] += (sum(v for v, s in zip(lab, self.simple, strict=False) if len(s) == 1) + t[2]) % 2
            else:
                out[me] += 1
                out[you] -= 1
        out.update({k: 1 for k, v in real.items() if v % 2})
        return {str(k): v for k, v in sorted(out.items(), key=str) if v > 0}


def g_root(g, r):
    """Label of a neutral root: difference of two components of one multiplet."""
    at = {}
    for i, (m, _) in enumerate(g.comp):
        at.setdefault(m, {})[tuple(g.high[i].tolist())] = i
    for d in at.values():
        for q, i in d.items():
            j = d.get(tuple((np.array(q) - r).tolist()))
            if j is not None:
                return np.array(g.co[i], dtype=object) - np.array(g.co[j], dtype=object)
    raise ValueError("no matter charged under this root")


def subgroups(factors, y):
    """Only roots without hypercharge (y(root) = 0). [(name, [simple roots])] of every nontrivial product of regular subgroups, up to Weyl images inside each factor kept apart (they give different phases)."""
    opt = []
    for n, x in enumerate(factors):
        s = x.s
        if len(s) == 1:
            opt.append([None, *([(f"SU(2)#{n}", [s[0]])] if not y(s[0]) else [])])
        elif len(s) == 2 and (y(s[0]) or y(s[1])):
            opt.append([None, *[(f"SU(2) without Y in SU(3)#{n}", [r]) for r in (s[0], s[1], s[0] + s[1]) if not y(r)]])
        elif len(s) == 2:
            opt.append([None, (f"SU(3)#{n}", [s[0], s[1]]), *[(f"SU(2) in SU(3)#{n}", [r]) for r in (s[0], s[1], s[0] + s[1])]])
        else:
            raise ValueError("larger factor")
    for c in itertools.product(*opt):
        c = [x for x in c if x]
        if c:
            yield " x ".join(x[0] for x in c), [x[1] for x in c]


def main(defs, out, cap="119"):
    guard(float(cap))
    t0 = time.time()
    with open(defs, encoding="utf8") as fo:
        m = json.load(fo)["models"][0]
    f = rf.load(defs, 0, *m["engine (order of planes, torsion)"])
    g = ps.Group(f)
    res = {"key": m["key"], "W": [int(v) for v in g.w], "G0": g.div, "eaten types": Counter(map(str, g.eat_type)), "hidden factors": [[r.tolist() for r in x.s] for x in f.factors], "levels": [x.level for x in f.factors],
           "numbers": {str(k): len(v) for k, v in sorted(g.set.items())}}
    chars, cl = [], {}
    n = 0
    for c in ws.scan(g, 3, 1 << 12):
        n += 1
        opts = [o for o in g.test([(c, 3)]) or [] if o["grade"] in "AB"]
        if not opts or int(np.dot(g.w, c)) % 3:
            continue
        kinds = {wx.kind(o, [3]) for o in opts}
        k = next((k for k in kinds if k == "baryon triality" or k.startswith("Z3 of B + L")), None)
        if not k:
            continue
        on = g.even([(c, 3)])
        fl = bool(g.flat(on))
        x = [int(np.dot(g.co[i], c)) % 3 for i in g.s]
        o = next(o for o in opts if wx.kind(o, [3]) == k)
        # net number of singlets with the charge of a right-handed neutrino N (L H_u N neutral)
        q = -(o["phases"]["L"][0][0] + o["phases"]["Hu"][0]) % 3
        net = 0 if q == 0 else x.count(q) - x.count(-q % 3)
        chars.append((c, k, fl, net))
        z = cl.setdefault((k.split(" (")[0], len(on), fl, net), [0, [int(v) for v in c]])
        z[0] += 1
    res["characters that pass the phase tests"], res["tried"] = n, g.tried
    res["classes"] = [{"kind": k[0], "invariant": k[1], "Cartan D-flat": k[2], "net N": k[3], "characters": v[0], "chi": v[1]} for k, v in sorted(cl.items(), key=str)]
    print(m["key"], n, "of", g.tried, *res["classes"], round(time.time() - t0), "s", round(cm.memory()), "MB", sep="\n", flush=True)
    for x in f.factors:
        assert all(abs(f.lat.ip(np.array(f.t, float), r)) < 1e-3 for r in x.s)
    rows = res["kept groups"] = []
    for name, simple in subgroups(f.factors, lambda r: abs(float(f.lat.ip(r / rf.en.U, f.y))) > 1e-6):
        h = Sub(g, simple)
        stat, best = Counter(), None
        for c, k, fl, net in chars:
            if not fl or not ps.canonical(c, 3) or any(int(np.dot(s, c)) % 3 for s in h.step):
                continue
            tag = k.split(" (")[0] + f", net N {net}"
            stat[tag, "looked at"] += 1
            on = [p for p in h.single if int(np.dot(g.co[g.s[p]], c)) % 3 == 0]
            if not h.flat(on):
                stat[tag, "not D-flat with everything else broken"] += 1
                continue
            s = h.search(on)
            y = s and pv.exact(g, s)
            left = h.rest(np.array(c, dtype=object))
            stat[tag, ("exact D-flat point" if y else "no exact point found") + ", matter of H left " + json.dumps(left)] += 1
            if y and (best is None or len(left) < len(best["matter left"])):
                best = {"chi": [int(v) for v in c], "kind": tag, "matter left": left, "vevs": [list(map(int, g.comp[g.s[p]])) for p in s], "|v|^2": [str(v) for v in y]}
        rows.append({"H": name, "roots": [[r.tolist() for r in s] for s in simple], "statistics": {" | ".join(k): v for k, v in sorted(stat.items())}, "best": best})
        print(name, json.dumps(rows[-1]["statistics"]), round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, separators=(",", ":"), default=int)
        fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
