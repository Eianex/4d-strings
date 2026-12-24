# ruff: noqa: E501
"""Ranks of the Yukawa matrices of the light fields by order, with H_d the true partner of H_u (task wide-proton).

Corrects a2cubed_proton_vacuum.Vacuum.yukawas and a2cubed_proton_thin.Terms.score, which took any massless doublet as H_d and counted rounding noise as rank
(found by a2cubed-51-check). Here:
 - every mass matrix is split in blocks by the charge under the group kept by the vevs, so massless fields of different charge never mix;
 - H_u is a massless H_u of a block; H_d is a massless L with the opposite charge (W minus H_u). If several L have that charge, the symmetry does not tell H_d
   from a lepton and a random combination of them is used, which gives the generic rank. If no H_u is massless up to K vevs, mu exists: the smallest
   singular pair of each block is tuned to zero and this is said;
 - ranks do not depend on the size of the vevs, so they are random complex numbers of modulus 0.6 to 1.4 and singular values are compared with TOL times the norm the
   entries would have without cancellation; `gap` = smallest kept over largest dropped singular value, printed as a check on TOL.
 - `any order`: matching number with entries allowed by the kept group and by charges with non-negative powers of the vevs (cone). An upper bound.
Coefficients are generic (random hidden-invariant tensors). A zero is a zero up to K vevs whatever the coefficients.
Run: python FILE DEFINITIONS.json CHECK.jsonl|wide VACUA.jsonl OUT.jsonl K LINE|all ...
"""

import itertools
import json
import sys
import time

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np

TOL = 1e-9


class Light(pv.Vacuum):
    def __init__(self, f, g, s, kmax, seed=0):
        super().__init__(f, g, s, np.ones(len(s)), kmax)
        rng = np.random.default_rng(seed)
        self.v = rng.uniform(0.6, 1.4, len(s)) * np.exp(2j * np.pi * rng.random(len(s)))
        self.x, self.w, _, self.mod = g.phases(pv.kept(g, s))
        self.at = {c: k for k, c in enumerate(g.comp)}
        self.gaps, self.cones = [], {}

    def ph(self, c):
        return self.x[self.at[tuple(c)]]

    def op(self, a, b=None):
        """W - a (- b)."""
        b = b or (0,) * len(self.mod)
        return tuple((w - x - y) % n for w, x, y, n in zip(self.w, a, b, self.mod, strict=True))

    def split(self, m, size):
        """(rank, u, vh): singular vectors with rank against `size`."""
        u, s, v = np.linalg.svd(m)
        cut = TOL * max(size, 1e-300)
        r = int((s > cut).sum())
        if r and r < len(s) and s[r] > 0:
            self.gaps.append(float(s[r - 1] / s[r]))
        elif r:
            self.gaps.append(float(s[r - 1] / cut))
        return r, u, v

    def cone(self, q):
        k = tuple(int(v) for v in q)
        if k not in self.cones:
            self.cones[k] = super().cone(q)
        return self.cones[k]

    def fields(self):
        """Massless combinations {type: (matrix components x light, [charge of each])} and the doublet blocks."""
        st, self.lt, self.orders, self.missing = self.st, {}, {}, {}
        for a, b in self.g.pairs():
            A, B = st.comps(a) if a in st.by else [], st.comps(b) if b in st.by else []
            ms = self.matrix(A, B, a == b) if A and B else [np.zeros((len(A), len(B)), complex)] * (self.k + 1)
            tot, size = sum(ms), sum(np.linalg.norm(m) for m in ms)
            pa, pb = [self.ph(c) for c in A], [self.ph(c) for c in B]
            la, lb, qa, qb, rk, blocks = [], [], [], [], 0, {}
            for p in sorted({*pa, *(self.op(q) for q in pb)}):
                i, j = [k for k, q in enumerate(pa) if q == p], [k for k, q in enumerate(pb) if self.op(q) == p]
                r, u, v = self.split(tot[np.ix_(i, j)], size) if i and j else (0, np.eye(len(i)), np.eye(len(j)))
                rk += r
                na, nb = np.zeros((len(A), len(i) - r), complex), np.zeros((len(B), len(j) - r), complex)
                na[i], nb[j] = u[:, r:].conj(), v[r:].conj().T
                la, qa, lb, qb = [*la, *na.T], [*qa, *[p] * na.shape[1]], [*lb, *nb.T], [*qb, *[self.op(p)] * nb.shape[1]]
                blocks[p] = i, j, r, u, v
            self.lt[a] = np.array(la, complex).reshape(len(la), len(A)).T, qa
            self.lt[b] = np.array(lb, complex).reshape(len(lb), len(B)).T, qb
            self.orders[rt.name(b)] = [self.total_rank(ms[: k + 1], pa, pb, size) for k in range(self.k + 1)]
            eat = self.g.eat_type.count(a) if a != b else 0  # the root and its negative are both listed: one pair
            want = min(len(A), len(B)) - (ps.HU in (a, b)) - eat
            if rk < want:
                self.missing[rt.name(b)] = want - rk
            if ps.HU in (a, b):
                self.hside, self.blocks, self.doublets = a == ps.HU, blocks, (A, B)

    def total_rank(self, ms, pa, pb, size):
        tot, r = sum(ms), 0
        for p in set(pa):
            i, j = [k for k, q in enumerate(pa) if q == p], [k for k, q in enumerate(pb) if self.op(q) == p]
            if i and j:
                r += int((np.linalg.svd(tot[np.ix_(i, j)], compute_uv=False) > TOL * max(size, 1e-300)).sum())
        return r

    def higgs(self):
        """[(name, H_u vector, H_d vector, lepton matrix, [their charges])]."""
        H, Ls = self.lt[ps.HU], self.lt[ps.L]
        rng, out = np.random.default_rng(5), []
        mix = lambda m: m @ (rng.normal(size=m.shape[1]) + 1j * rng.normal(size=m.shape[1]))  # noqa: E731
        if H[0].shape[1]:
            for p in sorted(set(H[1])):
                hu = H[0][:, [k for k, q in enumerate(H[1]) if q == p]]
                d = [k for k, q in enumerate(Ls[1]) if q == self.op(p)]
                if d:
                    out.append(("massless", p, hu.shape[1], mix(hu), *self.leptons(Ls[0], d, rng)))
            return out
        for p, (i, j, r, u, v) in self.blocks.items():
            if not r:
                continue
            nh, nl = (len(self.doublets[0]), len(self.doublets[1])) if self.hside else (len(self.doublets[1]), len(self.doublets[0]))
            (ih, il), (vh, vl) = ((i, j), (u[:, r - 1].conj(), v[r - 1].conj())) if self.hside else ((j, i), (v[r - 1].conj(), u[:, r - 1].conj()))
            hu, extra = np.zeros(nh, complex), np.zeros((nl, 1), complex)
            hu[ih], extra[il, 0] = vh, vl
            pl = self.op(p) if self.hside else p
            m = np.hstack([Ls[0], extra])
            q = [*Ls[1], pl]
            out.append(("tuned", self.op(pl), 1, hu, *self.leptons(m, [k for k, z in enumerate(q) if z == pl], rng)))
        return out

    @staticmethod
    def leptons(m, d, rng):
        """H_d = random combination of the columns d; leptons = the rest."""
        c = rng.normal(size=len(d)) + 1j * rng.normal(size=len(d))
        q = np.linalg.svd(c[None].conj())[2][1:].conj().T
        rest = [k for k in range(m.shape[1]) if k not in d]
        return m[:, d] @ c, np.hstack([m[:, rest], m[:, d] @ q])

    def tensor(self, types, kmax, anti=False):
        """[{k: tensor}] of all terms with k vevs, and the mask of what charges allow at any order."""
        f, st = self.f, self.st
        cs = [st.comps(t) for t in types]
        out, ok = [np.zeros([len(c) for c in cs], complex) for _ in range(kmax + 1)], np.zeros([len(c) for c in cs], bool)
        for (r, a), (s, b), (c, d) in itertools.product(*(enumerate(x) for x in cs)):
            if (anti and s <= r) or self.op(self.ph(a), self.ph(b)) != self.ph(d):
                continue
            p = sum(f.mult[i]["perp"][j] for i, j in (a, b, d))
            if (p % 6).any():
                continue
            ok[r, s, c] = self.cone(p // 6)
            if anti:
                ok[s, r, c] = ok[r, s, c]
            if not ok[r, s, c]:
                continue
            for m in st.monomials((a[0], b[0], d[0]), -(p // 6), kmax, 0):
                if not m and not st.sm_n((a[0], b[0], d[0]), (a[1], b[1], d[1])):
                    continue
                z = self.term((a[0], b[0], d[0]), (a[1], b[1], d[1]), m, None)
                out[len(m)][r, s, c] += z
                if anti:
                    out[len(m)][s, r, c] -= z
        return out, ok

    def ranks(self, ms, left, right, size):
        out = []
        for k in range(len(ms)):
            x = left.T @ sum(ms[: k + 1]) @ right
            s = np.linalg.svd(x, compute_uv=False)
            r = int((s > TOL * max(size, 1e-300)).sum())
            if r < len(s) and s[r] > 0 and r:
                self.gaps.append(float(s[r - 1] / s[r]))
            out.append(r)
        return out

    def study(self):
        self.fields()
        up, uok = self.tensor((ps.Q, ps.U, ps.HU), self.k)
        dn, dok = self.tensor((ps.Q, ps.D, ps.L), self.k)
        le, lok = self.tensor((ps.L, ps.L, ps.E), self.k, True)
        size = lambda t: sum(np.linalg.norm(x) for x in t)  # noqa: E731
        lq, lu, ld, el = (self.lt[t][0] for t in (ps.Q, ps.U, ps.D, ps.E))
        res = {"mass ranks by order": self.orders, "pairs without mass": self.missing, "light Q, u, d, e": [x.shape[1] for x in (lq, lu, ld, el)], "Higgs": []}
        some = lambda v: np.abs(v) > 1e-9  # noqa: E731
        for kind, p, n, hu, hd, lep in self.higgs():
            allow = lambda ok, h, ax: np.tensordot(ok.astype(float), some(h).astype(float), (ax, 0)) > 0  # noqa: E731
            sup = lambda a, m, b: (np.abs(a).T > 1e-9).astype(float) @ m.astype(float) @ (np.abs(b) > 1e-9).astype(float) > 0  # noqa: E731
            top = lambda m: ps.rank(range(m.shape[0]), range(m.shape[1]), lambda i, j: m[i, j])  # noqa: E731
            mats = {
                "up": ([np.tensordot(x, hu, (2, 0)) for x in up], lq, lu, allow(uok, hu, 2), size(up)),
                "down": ([np.tensordot(x, hd, (2, 0)) for x in dn], lq, ld, allow(dok, hd, 2), size(dn)),
                "lepton": ([np.tensordot(hd, x, (0, 0)) for x in le], lep, el, np.tensordot(some(hd).astype(float), lok.astype(float), (0, 0)) > 0, size(le)),
            }
            res["Higgs"].append({"kind": kind, "charge of H_u": list(p), "massless H_u with it": n, "H_d mixes with leptons": bool(self.same(p)),
                                 **{k: {"rank up to k vevs": self.ranks(m, a, b, z), "any order, at most": top(sup(a, o, b))} for k, (m, a, b, o, z) in mats.items()}})
        res["least gap"] = float(f"{min(self.gaps, default=0):.1e}")
        return res

    def same(self, p):
        return sum(q == self.op(p) for q in self.lt[ps.L][1]) > 1


def short(h):
    return h["kind"], [h[k]["rank up to k vevs"][-1] for k in ("up", "down", "lepton")], [h[k]["any order, at most"] for k in ("up", "down", "lepton")]


def main(defs, check, vacua, out, kmax, *lines):
    todo = [json.loads(x) for x in open(vacua, encoding="utf8")]
    known = None if check == "wide" else ps.rows(check)
    last = None
    for n, r in enumerate(todo):
        if (lines != ("all",) and str(n) not in lines) or not r.get("set"):
            continue
        t0 = time.time()
        if last is None or last[0] != r["row"]:
            f = rf.load(defs, r["row"], *(known[r["row"]][:2] if known else r["engine"]))
            last = r["row"], f, ps.Group(f)
        _, f, g = last
        at = {tuple(c): j for j, c in enumerate(g.comp)}
        s = [g.s.index(at[tuple(c)]) for c in r["set"]]
        x = Light(f, g, s, int(kmax)).study()
        rec = {"line": n, "row": r["row"], **({"key": r["key"]} if "key" in r else {}), "grade": r.get("grade of the group", r.get("grade")), "vevs": len(s), "K": int(kmax), **x, "seconds": round(time.time() - t0)}
        with open(out, "a", encoding="utf8", newline="\n") as h:
            h.write(json.dumps(rec, separators=(",", ":"), default=int) + "\n")
        print(n, r.get("key", r["row"]), rec["grade"], len(s), "vevs; missing", x["pairs without mass"], "L", x["mass ranks by order"].get("L"), *(short(h) for h in x["Higgs"]), "gap", x["least gap"], rec["seconds"], "s", round(cm.memory()), "MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
