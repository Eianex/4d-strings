# ruff: noqa: E501
"""Which hidden groups of B8CDD4279DA2 can stay unbroken together with a Z3 that protects the proton? (task b8-hidden)

For each set H of the four hidden SU(2)_1: vevs = components without Standard Model charge that are singlets of H. A Z3 kept by such vevs can be multiplied by the
Cartan element of H, so only characters with neutral roots of H are looked at (one of each three). All order-3 characters of grade A or B are scanned
(a2cubed_proton_sym.py, mass and Yukawa conditions by phases). For each: D-flat set, one component of each multiplet, with exact |v|^2; what stays unbroken; the
matter of H that cannot pair under SM x H x Z3; charge of W; phases of the three light right-handed neutrinos.
Run: python FILE DEFS.json OUT.json [CAP MB]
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


class Kept(ps.Group):
    """Group with the D = 0 tools restricted to singlets of the kept hidden factors."""

    def keep(self, hs):
        f = self.f
        self.hs = hs
        roots = [f.factors[h].s[0] for h in hs]
        self.single = [p for p, i in enumerate(self.s) if all(f.mult[self.comp[i][0]]["hid"][h] == (0,) for h in hs)]
        x = np.vstack([self.high[self.s][self.single], np.array(f.t, float)]).astype(float) / rf.en.U
        assert all(abs(f.lat.ip(x, r)).max() < 1e-3 for r in roots), "t is orthogonal to the roots"
        self.need = int(np.linalg.matrix_rank(x, tol=1e-7))

    def flat(self, on):
        """Largest D-flat subset of `on` with full rank among the singlets of H."""
        a, n = self.A[:, on], len(on)
        if n < self.need or np.linalg.matrix_rank(a, tol=1e-7) < self.need:
            return None
        z = ps.linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a, a, -self.b], b_eq=np.zeros(len(a)), bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
        if z.status:
            return None
        p = [i for i, y in zip(on, z.x[:n], strict=True) if y > 1e-6]
        return p if p and np.linalg.matrix_rank(self.A[:, p], tol=1e-7) == self.need else None


def rest(g, chi):
    """{(type, phase): net number} of the H-charged multiplets left when everything allowed by SM x H x Z3 pairs; every H multiplet counted once by its highest component."""
    f, out, real = g.f, Counter(), Counter()
    w = int(np.dot(g.w, chi)) % 3
    for i, (m, h) in enumerate(g.comp):
        lab = f.mult[m]["hid"]
        wt = [f.factors[a].irrep(lab[a])[0] for a in range(len(f.factors))]
        # component index -> weights of each factor
        c = list(itertools.product(*(range(len(x)) for x in wt)))[h]
        if not any(lab[a] != (0,) for a in g.hs) or any(c[a] for a in g.hs):
            continue
        ph = int(np.dot(g.co[i], chi)) % 3
        t = g.type[i]
        r = tuple(lab[a][0] for a in g.hs)
        out[r, t, ph] += 1
        out[r, ps.bar(t), (w - ph) % 3] -= 1
        if t == ps.bar(t) and (2 * ph - w) % 3 == 0 and (sum(r) + t[2]) % 2:  # pseudo-real: an odd number leaves one without mass
            real[r, t, ph] += 1
    out.update({k: 1 for k, v in real.items() if v % 2})
    return {str(k): v for k, v in sorted(out.items(), key=str) if v > 0}


def main(defs, out, cap="119"):
    guard(float(cap))
    t0 = time.time()
    with open(defs, encoding="utf8") as fo:
        o, t = json.load(fo)["models"][0]["engine (order of planes, torsion)"]
    f = rf.load(defs, 0, o, t)
    g = Kept(f)
    roots = [x.s[0] for x in f.factors]
    x = np.array([[round(float(2 * f.lat.ip(np.array(c), r) / f.lat.ip(r, r))) for r in roots] for c in g.high])
    b = [6 - sum(int(v) ** 2 * (ty[0] * 0 + dim(ty)) for v, ty in zip(x[:, a], g.type, strict=True)) / 4 for a in range(4)]
    info = {"factors: root (432), level, b with all matter": [[r.tolist(), y.level, v] for r, y, v in zip(roots, f.factors, b, strict=True)], "W": [int(v) for v in g.w], "G0": g.div}
    print(info["factors: root (432), level, b with all matter"], g.div, flush=True)
    chars = [np.array(c, dtype=object) for blk in ws.scan(g, 3) for c in np.atleast_2d(blk)]
    print("characters", len(chars), "tried", g.tried, round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
    rows = []
    res = {"model": info, "characters that pass the phase tests": len(chars), "kept groups": rows}
    # phase of each hidden root: difference of two components of one doublet
    comp_at = {c: i for i, c in enumerate(g.comp)}
    step = []
    for a in range(4):
        i, m = next((i, m) for i, m in enumerate(f.mult) if m["hid"][a] == (1,) and sum(z != (0,) for z in m["hid"]) == 1)
        assert m["hdim"] == 2
        step.append(np.array(g.co[comp_at[i, 0]], dtype=object) - np.array(g.co[comp_at[i, 1]], dtype=object))
    for n in range(1, 5):
        for hs in itertools.combinations(range(4), n):
            g.keep(hs)
            stat, best = Counter(), []
            for chi in chars:
                if not ps.canonical(chi, 3) or any(int(np.dot(step[a], chi)) % 3 for a in hs):
                    continue
                opts = g.test([(chi, 3)])
                o = opts and wx.best([z for z in opts if z["grade"] in "AB"], [3])
                if not o:
                    continue
                kind = wx.kind(o, [3])
                stat[kind, "looked at"] += 1
                on = [p for p in g.single if int(np.dot(g.co[g.s[p]], chi)) % 3 == 0]
                if not g.flat(on):
                    stat[kind, "not D-flat with everything else broken"] += 1
                    continue
                left = rest(g, chi)
                s = search(g, on)
                if s is None:
                    stat[kind, "no set found that breaks every other root"] += 1
                    continue
                y = pv.exact(g, s)
                if y is None:
                    stat[kind, "no exact point"] += 1
                    continue
                stat[kind, "exact D-flat point"] += 1
                stat[kind, "matter of H left: " + json.dumps(left)] += 1
                ns = Counter(int(np.dot(g.co[p], chi)) % 3 for p in g.s)
                best.append({"chi": [int(v) for v in chi], "kind": kind, "grade": o["grade"], "mu allowed": o["mu"], "W": int(np.dot(g.w, chi)) % 3, "vevs": [list(map(int, g.comp[g.s[p]])) for p in s],
                             "|v|^2": [str(v) for v in y], "invariant singlets of H": len(on), "matter of H left": left, "singlets by phase": dict(sorted(ns.items())),
                             "phases": {k: str(v) for k, v in o["phases"].items()}, "anomaly sums mod 3": pv.anomalies(g, [(chi, 3)])[0]})
            if best:  # second route: mass matrices with real terms (all rules), every invariant singlet of H on
                chi = np.array(best[0]["chi"], dtype=object)
                on = [p for p in g.single if int(np.dot(g.co[g.s[p]], chi)) % 3 == 0]
                x = missing(f, g, on, 5)
                best[0]["real terms, up to 5 vevs, all invariant singlets of H on: pairs without mass"] = x
                print("real terms", x, flush=True)
            rows.append({"kept": hs, "statistics": {" | ".join(k): v for k, v in sorted(stat.items())}, "points": best})
            print(hs, "need rank", g.need, json.dumps(rows[-1]["statistics"], indent=1), round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, separators=(",", ":"), default=int)
        fo.write("\n")


def missing(f, g, on, k):
    """{type: pairs without mass} with random coefficients and sizes, all selection rules, up to k vevs; one Higgs pair is not discounted."""
    v, out = pv.Vacuum(f, g, on, np.ones(len(on)), k), {}
    rng = np.random.default_rng(1)
    v.v = rng.uniform(0.6, 1.4, len(on)) * np.exp(2j * np.pi * rng.random(len(on)))
    for a, b in g.pairs():
        aa, bb = (v.st.comps(t) if t in v.st.by else [] for t in (a, b))
        if aa and bb:
            m = sum(v.matrix(aa, bb, a == b))
            z = np.linalg.svd(m, compute_uv=False)
            out[str(b)] = min(len(aa), len(bb)) - int((z > 1e-9 * max(z[0], 1e-300)).sum())
    return out


def dim(t):
    d3 = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 1): 8, (2, 0): 6, (0, 2): 6}[t[0], t[1]]
    return d3 * (t[2] + 1)


def search(g, on, tries=20):
    """D-flat set with one component a multiplet; the only roots left besides colour and weak are those of H (2 each)."""
    rng, best = np.random.default_rng(0), None
    for _ in range(tries):
        s = g.flat(pv.choose(g, on, rng))
        if s and pv.roots_left(g, s) == 2 * len(g.hs) and (best is None or len(s) > len(best)):
            best = s
    return best


if __name__ == "__main__":
    main(*sys.argv[1:])
