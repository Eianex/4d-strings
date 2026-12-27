# ruff: noqa: E501
"""One set of vevs with everything at once, with real terms (parity-ceiling): exact search over all sets with a matter parity by cuts.

Master programme over the vevs: Cartan part of D = 0, every root and U(1) outside the Standard Model broken, the H_u of the cubic top without mu (`cov`: one covector for each L,
every order; `delay=M`: no term with fewer than M vevs; `free`), optionally F = 0 (`F=n`: every term of W with 3 to n neutral fields has two factors off; `C=n`: weaker and
necessary, no F equation is a single term). For each matrix (pairs, up, down, lepton) the supports of all terms with at most K vevs are listed beforehand. If the set of the
master leaves a matrix without its wanted rank (largest matching), the set is enlarged while the matrix stays deficient and the cut `some vev outside it is on` is added:
it holds for every admissible set. `impossible` = the master with these cuts is infeasible (HiGHS, floating point); it covers several components of one hidden multiplet.
A support counts only if its hidden invariant and all rules hold. The matching is the generic rank. `one`: one component of each multiplet (then D = 0 holds for every generator).
Run: python FILE DEFS.json a2cubed_wide.json CLASSES.jsonl OUT.jsonl K SECONDS MODE[/MODE...] MATRICES[+MATRICES...] KEY:POINT:H_u[:SEED] ...
     MODE e.g. cov  cov,one  delay=8,F=6     MATRICES (only those asked are built): comma list of d,e,Q,u,W,8,L,up,down,lepton or all, or -down for all but down
"""

import json
import sys
import time

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np
import parity_ceiling_bounds as pb
import parity_ceiling_joint as pj
import protected_two_all_on as ao
import protected_two_fzero as fz
import wide_proton_scan as ws
import wide_proton_set as st


def kernel(self, k, labs, most=1500):
    """rt.Tensors.kernel from the normal matrix, without keeping the large factor in memory. Beyond `most` products: None = not decided, counted as allowed."""
    if (k, labs) not in self.ker:
        reps = [self.f.factors[k].irrep(x) for x in labs]
        got = {(): None}
        for w, _ in reps:  # zero-weight products only, built weight by weight
            got = {(*c, j): (np.array(w[j][0]) if v is None else v + np.array(w[j][0])) for c, v in got.items() for j in range(len(w))}
            if len(got) > 60000:
                break
        idx = [c for c, v in got.items() if len(c) == len(reps) and not np.any(v)]
        if len(got) > 60000 or len(idx) > most:
            self.ker[k, labs] = None
            return None
        g = np.zeros((len(idx), len(idx)))
        for s in range(self.f.factors[k].rank):
            im = {}
            for c, t in enumerate(idx):
                for i, j in enumerate(t):
                    for a in np.flatnonzero(reps[i][1][s][:, j]):
                        im.setdefault((*t[:i], int(a), *t[i + 1 :]), []).append((c, reps[i][1][s][a, j]))
            for z in im.values():
                for a, x in z:
                    for b, y in z:
                        g[a, b] += x * y
        w, v = np.linalg.eigh(g) if idx else (np.zeros(0), np.zeros((0, 0)))
        self.ker[k, labs] = idx, v[:, w < 1e-9].copy()
    return self.ker[k, labs]


rt.Tensors.kernel = kernel
_call = rt.Tensors.__call__


def coefficient(self, ids, comps):
    if ids not in self.val:
        labs = [tuple(self.f.mult[i]["hid"][k] for i in ids) for k in range(len(self.f.factors))]
        if any(self.kernel(k, z) is None for k, z in enumerate(labs)):
            return 1.0
    return _call(self, ids, comps)


rt.Tensors.__call__ = coefficient


class Entries:
    """{entry: [(order, bit mask of its vevs)]}, minimal supports, all rules."""

    def __init__(self, m, kmax):
        self.m, self.k = m, kmax
        self.first = ao.First(m, min(kmax, 4))
        ao.deeper(self.first.v.st, kmax)
        self.memo = {}

    def __call__(self, ids):
        key = tuple(sorted(ids))
        if key not in self.memo:
            v, f = self.first.v, self.m.f
            c = [self.m.g.comp[i] for i in ids]
            base, hs, q, got = tuple(a for a, _ in c), tuple(h for _, h in c), None, []
            if len(ids) == 2:
                q = [f.mult[c[0][0]]["high"][c[0][1]], f.mult[c[1][0]]["low"][c[1][1]]]
                goal = -(q[0] + q[1])
            else:
                p = sum(f.mult[a]["perp"][h] for a, h in c)
                goal = None if (p % 6).any() else -(p // 6)
            for k in range(self.k + 1) if goal is not None else ():
                for t in v.st.monomials(base, goal, k, k):
                    s = sum(1 << i for i in set(t))
                    if any(r & ~s == 0 for _, r in got) or not (t or q is not None or v.st.sm_n(base, hs)):
                        continue
                    if v.term(base, hs, t, q):
                        got.append((k, s))
            self.memo[key] = got
        return self.memo[key]


    def mu(self, h, b, top):
        """Supports of H_u L up to `top` vevs, more than eight included."""
        got = list(self((h, b)))
        for k in range(self.k + 1, top + 1):
            if (h, b, k) not in self.memo:
                f, (i, c), (j, d) = self.m.f, self.m.g.comp[h], self.m.g.comp[b]
                q = [f.mult[i]["high"][c], f.mult[j]["low"][d]]
                self.memo[h, b, k] = [(k, s) for s in {sum(1 << n for n in set(t)) for t in pb.longer(self.first.v.st, (i, j), -(q[0] + q[1]), k) if self.first.v.term((i, j), (c, d), t, q)}]
            got += [x for x in self.memo[h, b, k] if not any(r & ~x[1] == 0 for _, r in got)]
        return got


class Matrix:
    def __init__(self, m, name, data, ent):
        self.name, (self.r, self.c, terms, self.want) = name, data
        self.t = {}
        for a in self.r:
            for b in self.c:
                z = sorted(x for ids in terms(a, b) if m.ok(*ids) and pb.cone(m, ids) for x in ent(ids))
                keep = []
                for k, s in z:
                    if not any(r & ~s == 0 for _, r in keep):
                        keep.append((k, s))
                if keep:
                    self.t[a, b] = keep

    def rank(self, on, kmax=99):
        ok = {ab for ab, t in self.t.items() if any(k <= kmax and s & ~on == 0 for k, s in t)}
        return ps.rank(self.r, self.c, lambda a, b: (a, b) in ok)

    def largest(self, on, n, rng):
        """`on` enlarged while the matrix lacks rank."""
        for i in rng.permutation(n):
            if not on >> int(i) & 1 and self.rank(on | 1 << int(i)) < self.want:
                on |= 1 << int(i)
        return on

    def orders(self, on):
        """Least orders at which the rank grows to 1, 2, ..."""
        out = []
        for k in range(20):
            out += [k] * (self.rank(on, k) - len(out))
        return out


def search(m, mats, ent, h, mode, seconds, seed, w=None):
    rng, end = np.random.default_rng(seed), time.time() + seconds
    p = co.Programme(m)
    if "one" not in mode:
        fz.free_pairs(p, m)
    p.cost[: len(p.s)] = (-0.5 - 0.5 * rng.random(len(p.s))).tolist()
    ls = [b for b in co.sets(m, ps.L) if m.ok(h, b)]
    if "cov" in mode:
        for b in ls:
            p.covector([(h, b)])
    for z in mode:
        if z.startswith("delay="):
            for b in ls:
                for k, s in ent.mu(h, b, int(z[6:]) - 1):
                    if k < int(z[6:]):
                        i = [j for j in range(len(m.vev)) if s >> j & 1]
                        p.add([p.s[j] for j in i], 1, -np.inf, len(i) - 1)
        if z[:2] in ("F=", "C="):
            (fz.add_f if z[0] == "F" else fz.add_cancel)(p, [c for c in w if sum(c.values()) <= int(z[2:])])
    q, br = m.qf[m.vev], st.breakers(m)
    _, sv, vh = np.linalg.svd(q)
    span = vh[: int((sv > 1e-8 * sv[0]).sum())]
    for v in br.values():
        p.add([p.s[j] for j in v], 1, 1, np.inf)
    n, cuts = len(m.vev), 0
    while time.time() < end:
        s, on = p.solve(max(5, end - time.time()), 0.3)
        if on is None:
            return s, None, cuts
        k = [m.vev.index(i) for i in on]
        _, sv, vh = np.linalg.svd(q[k] @ span.T)
        free = vh[int((sv > 1e-8 * sv[0]).sum()) :] @ span
        new = [[j for j in range(n) if abs(q[j] @ u) > 1e-7] for u in free]
        mask = sum(1 << j for j in k)
        bad = [x for x in mats if x.rank(mask) < x.want]
        for x in bad:
            for _ in range(3):
                big = x.largest(mask, n, rng)
                new.append([j for j in range(n) if not big >> j & 1])
        if not new:
            return "found", on, cuts
        for c in {tuple(c) for c in new}:
            if not c:
                return "impossible: a matrix lacks rank with everything on", None, cuts
            p.add([p.s[j] for j in c], 1, 1, np.inf)
            cuts += 1
    return "time", None, cuts


def main(defs, wide, classes, out, kmax, seconds, modes, groups, *which):
    fz.watch(2300)
    known = {x["key"]: (n, x) for n, x in enumerate(ws.definitions(wide, defs))}
    rows, last = {r["key"]: r for r in map(json.loads, open(classes, encoding="utf8"))}, None
    for z in which:
        key, point, hu, *seed = z.split(":")
        if last != (key, point, hu):
            t0, last = time.time(), (key, point, hu)
            n, x = known[key]
            f = rf.load(defs, n, *x["engine (order of planes, torsion)"])
            g = ps.Group(f)
            m, q = st.model(f, g, key), rows[key]["points"][int(point)]
            m.symmetry([(np.array(q["chi"]), q.get("n", 2))])
            rf.FULL, rf.EVEN, rf.ODD = rf.sums()
            h = {m.name(i): i for i in range(len(g.comp))}[hu]
            ent = Entries(m, int(kmax))
            ask, mats = set(groups.replace("+", ",").split(",")), []
            for k, d in pj.wanted(m, h).items():
                if k in ask or "all" in ask or "-" in groups:
                    mats.append(Matrix(m, k, d, ent))
                    print("  ", k, "wanted", mats[-1].want, "with all on", mats[-1].orders((1 << len(m.vev)) - 1), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
            every = (1 << len(m.vev)) - 1
            print(key, "class", q["class"], "H_u", hu, "K", kmax, {x.name: (x.want, x.rank(every), sum(map(len, x.t.values()))) for x in mats}, "(wanted, rank with all on, supports)", f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
            top = max([int(y[2:]) for mode in modes.split("/") for y in mode.split(",") if y[:2] in ("F=", "C=")], default=0)
            far = max([int(kmax), *(int(y[6:]) - 1 for mode in modes.split("/") for y in mode.split(",") if y[:6] == "delay=")])
            w = fz.superpotential(ent.first, top) if top else None
            if w:
                print("terms of W up to degree", top, len(w), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
        for mode in modes.split("/"):
            for group in groups.split("+"):
                t0, ask = time.time(), set(group.strip("-").split(","))
                use = [x for x in mats if "all" in ask or (x.name in ask) != group.startswith("-")]
                s, on, cuts = search(m, use, ent, h, set(mode.split(",")), float(seconds), int(*seed or [0]), w)
                r = {"key": key, "class": q["class"], "H_u": hu, "K": int(kmax), "mode": mode, "asked": group, "seed": int(*seed or [0]), "answer": str(s), "cuts": cuts, "seconds": round(time.time() - t0)}
                if on:
                    mask = sum(1 << m.vev.index(i) for i in on)
                    r["orders"] = {x.name: x.orders(mask) for x in mats}
                    r["missing"] = {x.name: x.want - x.rank(mask) for x in mats if x.rank(mask) < x.want}
                    r["mu, first order"] = {m.name(b): min((k for k, s in ent.mu(h, b, far) if s & ~mask == 0), default=None) for b in co.sets(m, ps.L) if m.ok(h, b)}
                    if w:
                        r["F terms violated"] = fz.f_left(w, {m.vev.index(i) for i in on})
                    r["set"] = [m.name(i) for i in on]
                with open(out, "a", encoding="utf8", newline="\n") as fo:
                    fo.write(json.dumps(r) + "\n")
                print({k: (len(v) if k == "set" else v) for k, v in r.items()}, f"{cm.memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
