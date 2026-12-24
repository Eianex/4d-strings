# ruff: noqa: E501
r"""Filters added after the start (task wide-tests), on sets of vevs that already pass tests 3, 4 and P.

(a) dimension 5: Q Q Q L and u u d e, as direct terms and by exchange of the heavy colour triplets, A M^+ B, on the massless fields; also the
    dimension-4 terms u d d, Q L d, L L e of the massless fields (no parity distinguishes H_d from L here unless the set has one);
(b) ranks of the up matrix of the protected H_u and of the down and lepton matrices for a random massless H_d;
(c) size of the largest down entry against the top.
Every coefficient is generic: a random invariant tensor of the hidden groups times a number of modulus 1/3 to 3. |v|^2 is the D-flat point scaled so
that the largest vev is 0.3 M_s, as in a2cubed_rank_tests.Study.matrices. Terms with at most KMAX vevs. Sizes are orders of magnitude, not predictions.
Run: python FILE DEFINITIONS.json ANNEAL.jsonl OUT.jsonl KMAX [ROW:TORSION:ORDER ...]
"""

import itertools
import json
import sys
import time

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np

Q, U, D, L, E, T, H = (0, 1, 1, 1), (1, 0, 0, -4), (1, 0, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6), (0, 1, 0, -2), (0, 0, 1, 3)


class Set:
    def __init__(self, st, vevs, kmax, seed=0):
        self.st, self.f, self.kmax = st, st.f, kmax
        st.ten = rt.Tensors(st.f, seed)
        st.set_vevs([tuple(v) for v in vevs])
        self.s, x = st.flat(range(len(vevs)))
        self.x = x
        st.mass_terms()
        v = np.zeros(len(vevs))
        v[self.s] = 0.3 * np.sqrt(x / x.max())
        self.size = v
        self.seen = {}
        self.light = {t: self.null(t) for t in (Q, U, D, L, E)}

    def mass(self, t):
        return sum(self.st.matrices(t, self.s, self.x))

    def null(self, t):
        """Massless combinations of the fields of type t (columns)."""
        if not self.st.terms[t][1]:
            return np.eye(len(self.st.comps(t)))
        return rt.null(self.mass(t))

    def value(self, base):
        """(sum of the terms base x vevs with k <= KMAX, least k) for a tuple of components."""
        f, st = self.f, self.st
        key = tuple(sorted(base))
        if key in self.seen:
            return self.seen[key]
        p = sum(f.mult[i]["perp"][c] for i, c in base)
        z, low = 0.0, None
        if not (p % 6).any():
            ids = tuple(i for i, _ in base)
            for m in st.monomials(ids, -(p // 6), self.kmax, 1 if len(base) == 2 else 0):
                if any(self.size[n] == 0 for n in m):
                    continue
                full = (*ids, *(st.v[n][0] for n in m))
                cc = (*(c for _, c in base), *(st.v[n][1] for n in m))
                if not self.rule_n(base, m):
                    continue
                o = sorted(range(len(full)), key=lambda n: full[n])
                c = st.ten(tuple(full[n] for n in o), tuple(cc[n] for n in o))
                if c:
                    z += c * np.prod(self.size[list(m)])
                    low = len(m) if low is None else min(low, len(m))
        self.seen[key] = z, low
        return self.seen[key]

    def rule_n(self, base, m):
        f = self.f
        ids = [i for i, _ in base] + [self.st.v[n][0] for n in m]
        if any(f.mult[i]["g"][0] % 2 for i in ids):
            return True
        parts = []
        for i, c in base:
            w = f.mult[i]
            parts.append([w["high"][c] - x * f.sm[0] - y * f.sm[1] - z * f.sm[2] for x, y, z in w["smw"]])
        vq = [self.st.vq[n] for n in m]
        tot = sum(vq) if vq else 0
        for n, q in enumerate(itertools.product(*parts)):
            if n > 400:
                return True  # not decided: keep the term
            if not np.any(sum(q) + tot) and f.rule_n(ids, [*q, *vq]):
                return True
        return False

    def tensor(self, *types):
        cs = [self.st.comps(t) for t in types]
        y, low = np.zeros([len(c) for c in cs], complex), None
        for idx in itertools.product(*(range(len(c)) for c in cs)):
            z, k = self.value(tuple(c[i] for c, i in zip(cs, idx, strict=True)))
            y[idx] = z
            if k is not None:
                low = k if low is None else min(low, k)
        return y, low


def odd(y, a):
    """`value` does not see the order of the fields: colour (u d d) and weak (L L e) make the term odd under the exchange of the axes a and a + 1."""
    n = y.shape[a]
    x = np.sign(np.arange(n)[None] - np.arange(n)[:, None])
    return y * x.reshape([n if k in (a, a + 1) else 1 for k in range(y.ndim)])


def project(y, *mats):
    for n, m in enumerate(mats):
        if m is not None:
            y = np.moveaxis(np.tensordot(y, m, (n, 0)), -1, n)
    return y


def study(st, r, kmax, seed=0):
    s = Set(st, r["vevs"], kmax, seed)
    li, rng, out = s.light, np.random.default_rng(seed), {}
    out["massless Q, u, d, L, e"] = [li[t].shape[1] for t in (Q, U, D, L, E)]
    h = [st.comps(H).index(tuple(r["H_u"]))]
    up, _ = s.tensor(Q, U, H)
    up = project(up, li[Q], li[U])[:, :, h[0]]
    qdl, k1 = s.tensor(Q, D, L)
    lle, k2 = s.tensor(L, L, E)
    qdl, lle = project(qdl, li[Q], li[D], li[L]), project(odd(lle, 0), li[L], li[L], li[E])
    n = li[L].shape[1]
    hd = rng.normal(size=n) + 1j * rng.normal(size=n)
    hd /= np.linalg.norm(hd)
    q = np.linalg.svd(hd[None].conj())[2][1:].T  # the other massless doublets: the leptons
    sv = lambda m: [float(f"{x:.1e}") for x in np.linalg.svd(m, compute_uv=False)[:3]]  # noqa: E731
    out["up"], out["down"], out["lepton"] = sv(up), sv(qdl @ hd), sv(q.T @ np.tensordot(lle, hd, (1, 0)))
    out["largest down entry over all massless doublets / top"] = float(f"{np.abs(qdl).max() / max(np.abs(up).max(), 1e-99):.1e}")
    out["least number of vevs of Q d L, L L e"] = [k1, k2]
    udd, k3 = s.tensor(U, D, D)
    udd = project(odd(udd, 1), li[U], li[D], li[D])
    out["u d d, largest, least number of vevs"] = [float(f"{np.abs(udd).max():.1e}"), k3]
    # triplet exchange: T = (3, 1)_-1/3 rows, d columns
    m = s.mass(D)  # rows d, columns T
    u_, w, vh = np.linalg.svd(m)
    k = int((w > 1e-10 * w[0]).sum())
    inv = vh[:k].conj().T @ np.diag(1 / w[:k]) @ u_[:, :k].conj().T  # columns T x rows d
    qqt, a1 = s.tensor(Q, Q, T)
    qld, b1 = s.tensor(Q, L, D)
    c = np.einsum("ijt,td,kld->ijkl", project(qqt, li[Q], li[Q], None), inv, project(qld, li[Q], li[L], None))
    uet, a2 = s.tensor(U, E, T)
    udd2, b2 = s.tensor(U, D, D)
    c2 = np.einsum("iet,td,jkd->iejk", project(uet, li[U], li[E], None), inv, project(odd(udd2, 1), li[U], li[D], None))
    out["exchange Q Q Q L, u u d e: largest coefficient x M_s"] = [float(f"{np.abs(x).max():.1e}") for x in (c, c2)]
    out["exchange: least vevs of QQT, QLd, ueT, udd"] = [a1, b1, a2, b2]
    out["direct: least number of vevs of Q Q Q L, u u d e"] = [direct(s, (Q, Q, Q, L)), direct(s, (U, U, D, E))]
    out["(a) none up to KMAX"] = not c.any() and not c2.any() and out["direct: least number of vevs of Q Q Q L, u u d e"] == [None, None]
    out["(b) three ranks 3"] = all(len(out[k]) == 3 and out[k][2] > 1e-10 * max(out[k][0], 1e-99) for k in ("up", "down", "lepton"))
    out["(c) down smaller than the top by order"] = out["least number of vevs of Q d L, L L e"][0] != 0 or bool(np.abs(qdl).max() < 0.3 * np.abs(up).max())
    return out


def direct(s, types, kmax=2):
    """Least number of vevs (up to 2) of a direct quartic term, all fields of the types."""
    keep, s.kmax = s.kmax, kmax
    low = None
    for b in itertools.product(*(s.st.comps(t) for t in types)):
        if b[0] > b[1] or (types[2] == types[1] and b[1] > b[2]):
            continue
        k = s.value(b)[1]
        if k is not None and (low is None or k < low):
            low = k
        if low == 0:
            break
    s.kmax = keep
    return low


def main(defs, sets, out, kmax, *models):
    with open(sets, encoding="utf8") as fo:
        rows = [json.loads(x) for x in fo]
    for r in rows:
        if (models and r["model"] not in models) or not r.get("sets"):
            continue
        row, tor, o = map(int, r["model"].split(":"))
        st = rt.Study(rf.load(defs, row, o, tor))
        st.content()
        st.up()
        for n, e in enumerate(sorted(r["sets"], key=lambda e: e["copies (all, chosen, light)"])):
            t0 = time.time()
            x = study(st, e, int(kmax))
            x = {"model": r["model"], "set": n, "copies": e["copies (all, chosen, light)"], "vevs": len(e["vevs"]), **x, "seconds": round(time.time() - t0), "peak MB": round(cm.memory())}
            with open(out, "a", encoding="utf8") as fo:
                fo.write(json.dumps(x, default=lambda v: v.item()) + "\n")
            print(json.dumps(x, default=lambda v: v.item()), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
