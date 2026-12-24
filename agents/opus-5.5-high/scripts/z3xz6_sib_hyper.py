"""Test 1 of z3xz6-siblings, second half: every hypercharge of the spectra of z3xz6_sib_spectra.py.

Colour = a whole A2 factor, weak = a whole A1 factor of the gauge group (all pairs of factors).
Y lives in the d U(1)s orthogonal to ALL roots, is orthogonal to Tr q and has k_Y = 2 Y^2 <= 26/3.
Net content exactly 3 (Q, u, d, L, e). Search: take a net entry; its charge is a family value, or is
cancelled by an entry of opposite sign, or (real representation) is zero: each option is one linear
condition on Y. Branch on the entry with fewest options; cut when the least 2 Y^2 is too large.
Complete unless the node limit is hit (then "full" is false). Result: affine subspaces of Y.
Run: PYTHONPATH=CHECK_SCRIPTS python FILE SPECTRA OUT [NODES]
"""

import json
import sys
import time
from collections import Counter, defaultdict

import numpy as np
import z3xz6_check_content as ct

KMAX = 26 / 3 + 1e-6
AIM = {"Q": {1 / 6: 3}, "T": {-2 / 3: 3, 1 / 3: 3}, "L": {-1 / 2: 3}, "e": {1.0: 3}}


def full(rows):
    q = np.array(rows, np.int64).reshape(-1, 18)
    return np.hstack([q[:, :6], q[:, :6], q[:, 6:]])


class Spec:
    """Charges in 18 orthonormal coordinates, simple factors, U(1) space."""

    def __init__(self, d):
        self.d = d
        self.root = ct.embed(full([v[2:] for v in d["vectors"]]))
        self.factors = ct.factors(self.root)
        f = d["fermions"]
        self.sector = np.array([x[:2] for x in f])
        self.n = np.array([x[2] for x in f])
        self.q = ct.embed(full([x[3:] for x in f]))
        allq = np.vstack([self.q, self.root])
        _, s, v = np.linalg.svd(allq, full_matrices=False)
        self.span = v[s > 1e-6 * s[0]]
        r = self.root @ self.span.T
        _, s, v = np.linalg.svd(r)
        k = int((s > 1e-6).sum())
        self.u = v[k:] @ self.span  # orthonormal basis of the U(1) space
        self.trace = self.n @ self.q @ self.u.T
        self.rank = k

    def frames(self):
        """[(names, a, b, w)] coroot-like frame: labels are q.a etc. with a, b, w coroots."""
        a2 = [s for n, _, s in self.factors if n == "A2"]
        a1 = [s for n, _, s in self.factors if n == "A1"]
        for i, c in enumerate(a2):
            a, b = ct.simple_roots(c)
            for j, w in enumerate(a1):
                yield (i, j), [2 * x / (x @ x) for x in (a, b, w[0])]

    def level(self, i, kind):
        return [k for n, k, _ in self.factors if n == kind][i]

    def entries(self, co):
        """{(l1, l2, 2T): {U(1) key: [vector, copies]}} of the highest weights (hidden components
        and copies are summed)."""
        lab = self.q @ np.array(co).T
        z = np.round(lab).astype(int)
        assert np.abs(lab - z).max() < 1e-5
        x = self.q @ self.u.T
        by = defaultdict(list)
        for t, v, k in zip(z.tolist(), x, self.n.tolist(), strict=True):
            by[tuple(np.round(v * 1e4).astype(int))].append((v, tuple(t), k))
        out = defaultdict(dict)
        for key, rows in by.items():
            c = ct.multiplets([(*t, 0) for _, t, _ in rows], [k for *_, k in rows])
            for t, k in c.items():
                out[t[:3]][key] = [rows[0][0], k]
        return out


def orient(ent):
    """Net entries oriented so that Q has net +3: {kind: (matrix, numbers)}, or None."""
    net = {}
    for t, e in ent.items():
        for v, k in e.values():
            real = t[0] == t[1]
            s = 1
            tt = t
            if real:
                nz = np.flatnonzero(np.abs(v) > 1e-5)
                if not len(nz):
                    continue
                s = 1 if v[nz[0]] > 0 else -1
            elif t[0] < t[1]:
                tt, s = (t[1], t[0], t[2]), -1
            c = net.setdefault(tt, {}).setdefault(
                tuple(np.round(s * v * 1e3 + 0.1234).astype(int)), [s * v, 0]
            )
            c[1] += s * k
    net = {t: [(v, k) for v, k in e.values() if k] for t, e in net.items()}
    tot = {t: sum(k for _, k in e) for t, e in net.items()}
    nq = tot.get((1, 0, 1), 0)
    if abs(nq) != 3 or tot.get((1, 0, 0), 0) != -2 * nq:
        return None
    if any(tot[t] for t in tot if t[0] != t[1] and t not in ((1, 0, 1), (1, 0, 0))):
        return None
    o = 1 if nq > 0 else -1
    # Q is (1, 0; 1) with sign o; the antitriplets are minus the triplets
    out = {}
    for t, e in net.items():
        kind = {(1, 0, 1): "Q", (1, 0, 0): "T", (0, 0, 1): "L", (0, 0, 0): "e"}.get(t, str(t))
        if not e:
            continue
        real = t[0] == t[1]
        # left-handed (rep, v) with number k = (conjugate, -v) with number -k
        v = np.array([v for v, _ in e]) * (o if not real else 1)
        k = np.array([k for _, k in e]) * (o if not real else 1)
        if kind == "T":
            v, k = -v, -k
        out[kind] = (v, k, real)
    return out


class Search:
    def __init__(self, net, trace, limit):
        self.net, self.limit, self.nodes, self.full = net, limit, 0, True
        self.found, self.seen = [], set()
        d = len(trace)
        s = (np.zeros(d), np.eye(d))
        if np.linalg.norm(trace) > 1e-6:
            s = self.cut(s, trace, 0.0)
        v, k, _ = net["Q"]
        s = self.cut(s, k @ v, 0.5)
        if s is None:
            return
        v, k, _ = net["T"]
        s = self.cut(s, k @ v, -1.0)
        stack = [s] if s else []
        while stack:
            s = stack.pop()
            self.nodes += 1
            if self.nodes > limit:
                self.full = False
                break
            stack += self.step(s)

    @staticmethod
    def cut(s, z, c):
        """s = (least-norm point, orthonormal free directions (rows)); impose Y.z = c."""
        y, f = s
        p = f @ z
        k = np.linalg.norm(p)
        r = c - y @ z
        if k < 1e-5:
            return s if abs(r) < 1e-4 else None
        y = y + f.T @ p * r / k**2
        if 2 * y @ y > KMAX:
            return None
        e = p / k  # Householder: drop the direction e
        v = e.copy()
        g = 1.0 if v[0] >= 0 else -1.0
        v[0] += g
        h = np.eye(len(e)) - 2 * np.outer(v, v) / (v @ v)
        return y, (h @ f)[1:]

    def step(self, s):
        y, f = s
        proj = f.T @ f
        iu = np.triu_indices(len(y))
        key = hash(np.round(np.r_[y, proj[iu]] * 1e5 + 0.137).astype(np.int64).tobytes())
        if key in self.seen:
            return []
        self.seen.add(key)
        best = None
        for kind, (e, n, real) in self.net.items():
            aim = AIM.get(kind, {})
            c, p = e @ y, e @ proj
            fixed = np.abs(p).max(1) < 1e-4
            if real:  # orient every entry on this subspace
                lead = np.abs(p) > 1e-4
                j = lead.argmax(1)
                sg = np.where(p[np.arange(len(p)), j] < 0, -1, 1)
                sg = np.where(fixed, np.where(c < 0, -1, 1), sg)
                if kind == "L":
                    sg = np.where(fixed, -sg, sg)
                e, n, c, p = e * sg[:, None], n * sg, c * sg, p * sg[:, None]
            have, raw = Counter(), {}
            for x, k in zip(c[fixed], n[fixed], strict=True):
                if not (real and abs(x) < 1e-4):
                    r = round(float(x), 4) + 0.0
                    have[r] += int(k)
                    raw.setdefault(r, float(x))
            want = {round(a, 4) + 0.0: k for a, k in aim.items()}
            exact = {**raw, **{round(a, 4) + 0.0: a for a in aim}}
            left = {
                q: have.get(q, 0) - want.get(q, 0)
                for q in {*have, *want}
                if have.get(q, 0) != want.get(q, 0)
            }
            if fixed.all():
                if left:
                    return []
                continue
            grp = {}
            for i in np.flatnonzero(~fixed):
                k = tuple(np.round(np.r_[p[i], c[i]] * 1000 + 0.1234).astype(int))
                g = grp.setdefault(k, [e[i], 0])
                g[1] += int(n[i])
            free = [(v, k) for v, k in grp.values() if k]
            if not free:
                if left:
                    return []
                continue
            # a missing number at a value must be supplied by free entries of that sign
            for k in left.values():
                sup = (
                    sum(abs(m) for _, m in free)
                    if real
                    else sum(abs(m) for _, m in free if m * k < 0)
                )
                if sup < abs(k):
                    return []
            for v, k in free:
                opt = []
                if real:
                    # as (v, k) or (-v, -k): positive orientation at an aim, or zero, or cancelled
                    opt += [(v, a if k > 0 else -a) for a in aim]
                    opt.append((v, 0.0))
                    for q, m in left.items():
                        x = exact.get(q, q)
                        if q not in want or m > 0:
                            opt.append((v, x if m * k < 0 else -x))
                    for w, m in free:
                        if w is not v:
                            opt.append((v - w, 0.0) if m * k < 0 else (v + w, 0.0))
                else:
                    if k > 0:
                        opt += [(v, a) for a in aim]
                    for q, m in left.items():
                        if m * k < 0 and not (q in want and k > 0):
                            opt.append((v, exact.get(q, q)))
                    opt += [(v - w, 0.0) for w, m in free if m * k < 0]
                if best is None or len(opt) < len(best):
                    best = opt
                if len(best) < 2:
                    break
        if best is None:
            self.found.append(s)
            return []
        out = []
        for z, a in best:
            t = self.cut(s, z, a)
            if t:
                out.append(t)
        return out


def main(spectra, out, limit=20000):
    stat, t0 = Counter(), time.time()
    for line in open(spectra, encoding="utf8"):
        d = json.loads(line)
        name = d["name"], d["torsion"], d["lift"]
        stat["models"] += 1
        if "error" in d or d["N"] != 1:
            stat["error or N"] += 1
            print(name, d.get("error", d.get("N")))
            continue
        x = Spec(d)
        stat["with N = 1"] += 1
        any_net = False
        for fr, co in x.frames():
            net = orient(x.entries(co))
            if net is None:
                continue
            any_net = True
            t1 = time.time()
            z = Search(net, x.trace, int(limit))
            stat["pairs of factors searched"] += 1
            stat["not complete"] += not z.full
            stat["with a hypercharge"] += bool(z.found)
            stat["not complete, nothing found"] += (not z.full) and not z.found
            row = {
                "model": name,
                "group": " ".join(f"{n}({k})" for n, k, _ in x.factors),
                "frame": fr,
                "levels": [x.level(fr[0], "A2"), x.level(fr[1], "A1")],
                "co": [c.tolist() for c in co],
                "full": z.full,
                "nodes": z.nodes,
                "U(1)s": len(x.u),
                "Y": [
                    {
                        "kY": round(2 * y @ y, 5),
                        "free": len(f),
                        "y": (y @ x.u).tolist(),
                        "dirs": (f @ x.u).tolist(),
                    }
                    for y, f in sorted(z.found, key=lambda t: t[0] @ t[0])
                ],
            }
            with open(out, "a", encoding="utf8") as g:
                g.write(json.dumps(row) + "\n")
            print(
                name,
                row["group"],
                fr,
                row["levels"],
                "U1",
                len(x.u),
                "nodes",
                z.nodes,
                z.full,
                Counter((q["kY"], q["free"]) for q in row["Y"]).most_common(6),
                round(time.time() - t1, 1),
                flush=True,
            )
        stat["net colour content"] += any_net
    print(dict(stat), round(time.time() - t0), "s")


if __name__ == "__main__":
    main(*sys.argv[1:])
