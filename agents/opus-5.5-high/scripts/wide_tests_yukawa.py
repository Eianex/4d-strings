# ruff: noqa: E501
r"""Can the H_u of the top be protected at every order together with rank-3 up, down and lepton matrices? (task wide-tests, filter b)

One mixed integer program over all sets S of vevs (one component of each multiplet): D = 0; covector y with y.q >= 0 on S and
y.(H_u + L) > 0 for all L; masses for the coloured pairs; and for each Yukawa matrix a complete matching of the block matrix of the couplings and the masses
(rows Q + ubar, columns u + Qbar, and so on): without it the determinant on the massless families is zero. H_d is one component of an L field.
Two readings of "allowed":
  any    a term with any number of vevs needs y.(sum of the other charges) <= 0. "impossible" then holds at every order.
  real   allowed terms with at most KMAX vevs, all rules.
"impossible" is a floating-point answer of HiGHS with DELTA = 0.01, BIG = 300; "found" is only necessary for the ranks and is measured elsewhere.
Run: python FILE DEFINITIONS.json OUT.jsonl SECONDS KMAX ROW:TORSION:ORDER ...
"""

import itertools
import json
import sys
import time

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np
import wide_tests_protect as wp
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

Q, U, D, L, E, H = (0, 1, 1, 1), (1, 0, 0, -4), (1, 0, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6), (0, 0, 1, 3)
QB, UB, DB, EB = (rt.bar(t) for t in (Q, U, D, E))


class Terms:
    """Supports of the terms base x vevs with at most kmax vevs, over all singlet components."""

    def __init__(self, st, cov, kmax):
        self.st, self.cov, self.kmax, self.seen = st, cov, kmax, {}
        st.set_vevs(cov.vev)
        st.tables()

    def rule_n(self, base, m):
        f, st = self.st.f, self.st
        ids = [i for i, _ in base] + [st.v[n][0] for n in m]
        if any(f.mult[i]["g"][0] % 2 for i in ids):
            return True
        parts = [[f.mult[i]["high"][c] - x * f.sm[0] - y * f.sm[1] - z * f.sm[2] for x, y, z in f.mult[i]["smw"]] for i, c in base]
        vq = [st.vq[n] for n in m]
        tot = sum(vq) if vq else 0
        for n, q in enumerate(itertools.product(*parts)):
            if n > 300:
                return True  # not decided: kept
            if not np.any(sum(q) + tot) and f.rule_n(ids, [*q, *vq]):
                return True
        return False

    def __call__(self, *base):
        key = tuple(sorted(base))
        if key not in self.seen:
            f, st, out = self.st.f, self.st, {}
            p = sum(f.mult[i]["perp"][c] for i, c in base)
            if not (p % 6).any():
                ids = tuple(i for i, _ in base)
                for m in st.monomials(ids, -(p // 6), self.kmax, 1 if len(base) == 2 else 0):
                    if len(base) == 3 and not m and len(set(base)) < 3:
                        continue
                    s = frozenset(m)
                    if any(o <= s and k <= len(m) for o, k in out.items()):
                        continue
                    full, cc = (*ids, *(st.v[n][0] for n in m)), (*(c for _, c in base), *(st.v[n][1] for n in m))
                    o = sorted(range(len(full)), key=lambda n: full[n])
                    if st.ten(tuple(full[n] for n in o), tuple(cc[n] for n in o)) and self.rule_n(base, m):
                        out[s] = min(len(m), out.get(s, 99))
            self.seen[key] = sorted(((k, s) for s, k in out.items()), key=lambda z: (z[0], sorted(z[1])))
        return self.seen[key]


def blocks(st, h):
    """{name: (rows, columns, size, entry function)}: an entry is a tuple of fields; the last argument is H_d."""
    c = {t: st.comps(t) for t in (Q, U, D, L, E, H, QB, UB, DB, EB)}
    hs = [x for x in c[H] if x != h]
    return {
        "up": ([*c[Q], *c[UB]], [*c[U], *c[QB]], None, lambda r, k, a, b, hd: (r, k, h) if a and b else (r, k) if a != b else None, len(c[Q]), len(c[U])),
        "down": ([*c[Q], *c[DB]], [*c[D], *c[QB]], None, lambda r, k, a, b, hd: (r, k, hd) if a and b else (r, k) if a != b else None, len(c[Q]), len(c[D])),
        "lepton": ([*c[L], *c[EB]], [*c[E], *hs], None, lambda r, k, a, b, hd: (r, k, hd) if a and b and r != hd else (r, k) if a != b else None, len(c[L]), len(c[E])),
    }


def solve(st, cov, h, seconds, terms=None, want=("up", "down", "lepton"), delta=0.01, big=300.0, colour=True):
    nv, r = len(cov.vev), cov.q.shape[1]
    q = {t: (wp.charges(st, st.comps(t)) / cov.scale).astype(float) for t in (Q, U, D, L, E, H, QB, UB, DB, EB, *(t for t in st.types())) if st.comps(t)}
    q |= {rt.bar(t): (wp.charges(st, st.comps(rt.bar(t))) / cov.scale).astype(float) for t in st.types() if st.comps(rt.bar(t))}
    at = {c: q[t][i] for t in q for i, c in enumerate(st.comps(t))}
    col = (cov.q / cov.scale).astype(float)
    low, up, integ, ri, ci, va, lo, hi = ([] for _ in range(8))

    def var(n, a, b, i=0):
        k = len(low)
        low.extend([a] * n)
        up.extend([b] * n)
        integ.extend([i] * n)
        return list(range(k, k + n))

    def add(x, val, a, b):
        ri.extend([len(lo)] * len(x))
        ci.extend(x)
        va.extend([float(val)] * len(x) if np.isscalar(val) else map(float, val))
        lo.append(a)
        hi.append(b)

    y, s, x, z = var(r, -1, 1), var(nv, 0, 1, 1), var(nv, 0, big), var(1, 1e-3, np.inf)
    for k in range(nv):
        m = np.abs(col[k]).sum()
        add([*y, s[k]], [*col[k], -m], -m, np.inf)
        add([x[k], s[k]], [1, -1], 0, np.inf)
        add([x[k], s[k]], [1, -big], -np.inf, 0)
    for lep in st.comps(L):
        add(y, at[h] + at[lep], delta, np.inf)
    for c in range(r):
        add([*x, *z], [*col[:, c], float(cov.t[c] / cov.scale[c])], 0, 0)
    by = {}
    for k, (i, _) in enumerate(cov.vev):
        by.setdefault(i, []).append(s[k])
    for k in by.values():
        if len(k) > 1:
            add(k, 1, 0, 1)
    memo = {}

    def allowed(base):
        """Variable that can be 1 only if the product of the fields has an allowed term; None if there is none."""
        key = tuple(sorted(base))
        if key in memo:
            return memo[key]
        if terms is None:
            w = sum(at[b] for b in base)
            e = var(1, 0, 1, 1)[0]
            m = np.abs(w).sum()
            add([*y, e], [*w, m], -np.inf, m)
        else:
            sup = terms(*base)
            e = None
            if sup:
                e = var(1, 0, 1, 1)[0]
                if any(not m for _, m in sup):
                    pass
                else:
                    v = var(len(sup), 0, 1)
                    add([e, *v], [1, *[-1] * len(v)], -np.inf, 0)
                    for u, (_, m) in zip(v, sup, strict=True):
                        for n in m:
                            add([u, s[n]], [1, -1], -np.inf, 0)
        memo[key] = e
        return e

    def matching(rows, cols, size, entry):
        rr, cc, every = {}, {}, []
        for i, j in itertools.product(range(len(rows)), range(len(cols))):
            for a in entry(i, j):
                e = var(1, 0, 1, 1)[0]
                for b in a:
                    add([e, b], [1, -1], -np.inf, 0)
                rr.setdefault(i, []).append(e)
                cc.setdefault(j, []).append(e)
                every.append(e)
        if len(cc) < size or len(rr) < size:
            return False
        for g in (*rr.values(), *cc.values()):
            add(g, 1, 0, 1)
        add(every, 1, size, np.inf)
        return True

    if colour:
        for t in st.types():
            if not (t[0] or t[1]):
                continue
            R, C = st.comps(t), st.comps(rt.bar(t))
            n = min(len(R), len(C)) - st.eaten[t]
            if n <= 0:
                continue
            if t == rt.bar(t):
                for a in R:
                    e = [v for b in R if (v := allowed((a, b))) is not None]
                    if not e:
                        return "impossible", None
                    add(e, 1, 1, np.inf)
            elif not matching(R, C, n, lambda i, j, R=R, C=C: [(v,)] if (v := allowed((R[i], C[j]))) is not None else []):
                return "impossible", None
    hds = st.comps(L)
    hd = var(len(hds), 0, 1, 1)
    add(hd, 1, 1, 1)
    for name in want:
        rows, cols, _, f, na, nb = blocks(st, h)[name]
        size = len(cols) - (st.eaten[{"up": U, "down": D, "lepton": E}[name]])

        def entry(i, j, rows=rows, cols=cols, f=f, na=na, nb=nb, name=name):
            a, b = i < na, j < nb
            if a and b and name != "up":
                out = []
                for n, lep in enumerate(hds):
                    p = f(rows[i], cols[j], a, b, lep)
                    if p is not None and len(p) == 3 and (v := allowed(p)) is not None:
                        out.append((v, hd[n]))
                return out
            p = f(rows[i], cols[j], a, b, None)
            return [(v,)] if p is not None and (v := allowed(p)) is not None else []

        if not matching(rows, cols, size, entry):
            return "impossible", None
    a = milp(np.zeros(len(low)), constraints=LinearConstraint(coo_matrix((va, (ri, ci)), shape=(len(lo), len(low))).tocsr(), lo, hi), integrality=np.array(integ),
             bounds=Bounds(low, up), options={"time_limit": seconds})  # fmt: skip
    if a.x is None:
        return {2: "impossible"}.get(a.status, "time"), None
    return "found", [k for k in range(nv) if a.x[s[k]] > 0.5]


def main(defs, out, seconds, kmax, *models):
    for m in models:
        row, tor, o = map(int, m.split(":"))
        st = rt.Study(rf.load(defs, row, o, tor))
        st.content()
        st.up()
        cov = wp.Cover(st)
        terms = Terms(st, cov, int(kmax)) if int(kmax) else None
        for i in st.top:
            h, r = st.H[i], {}
            for tag, tm in (("any", None), *((("real", terms),) if terms else ())):
                for want in (("up",), ("up", "down", "lepton")):
                    if tag == "real" and r["any " + "+".join(want)][0] == "impossible":
                        continue
                    t0 = time.time()
                    a, on = solve(st, cov, h, float(seconds), tm, want)
                    r[tag + " " + "+".join(want)] = a, on and [cov.vev[k] for k in on]
                    print(m, h, tag, want, a, on and len(on), round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
            with open(out, "a", encoding="utf8") as fo:
                fo.write(json.dumps({"model": m, "H_u": h, "kmax": int(kmax), **r}, default=lambda v: v.item()) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
