# ruff: noqa: E501
"""Second calculation of the broken vectors of 5FFD60EB0115 (M11) with the matrices of the hidden group (task lean-fine, 26 December 2026).

lean_goldstone.py counts charges. Here every root of the factors that commute with colour and weak SU(2), those with hypercharge too, is a matrix on the whole
multiplets (Factor.irrep). For a character: a random vev on all the invariant neutral fields (generic rank = the largest rank any such vev can give), and
  plus, minus   rank of X -> X v and X -> X^+ v on the raising roots of 6Y = +6; with D = 0 the two norms are equal, |X v| = |X^+ v|, so a massive vector needs BOTH
  either        rank of X -> (X v, X^+ v): what is massive if D = 0 is given up
`point`   a D = 0 point (Cartan and neutral roots) by least squares in double precision (an example, the ranks above are the statement), and the number of unbroken generators there; 1 = hypercharge alone,
         4 = SU(2)_R x U(1).
Run: python FILE DEFS.json GOLDSTONE.json OUT.json [ORDER]     (GOLDSTONE.json of lean_goldstone.py; ORDER 2: matter parities, own scan)
"""

import json
import sys
from collections import Counter

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np
from b8_thresholds import guard
from scipy.linalg import block_diag
from scipy.optimize import least_squares, linprog


class Hidden:
    def __init__(self, f, g):
        self.f, self.g, self.n = f, g, len(g.comp)
        self.ops = []  # (root, 6Y, matrix on all components)
        lat, ipy = f.lat, lambda r: round(6 * float(f.lat.ip(np.array(r) / rf.en.U, f.y))) * (-1 if f.flip else 1)
        for k, fa in enumerate(f.factors):
            step = []
            for s in range(fa.rank):
                blocks = []
                for m in f.mult:
                    x = np.eye(1)
                    for j, (fb, lab) in enumerate(zip(f.factors, m["hid"], strict=True)):
                        w, e = fb.irrep(lab)
                        x = np.kron(x, e[s] if j == k else np.eye(len(w)))
                    blocks.append(x)
                step.append((tuple(int(v) for v in fa.s[s]), block_diag(*blocks)))
            have = dict(step)
            todo = list(step)
            for r, x in todo:
                for s, y in step:
                    c = y @ x - x @ y
                    t = tuple(a + b for a, b in zip(r, s, strict=True))
                    if np.abs(c).max() > 1e-9 and t not in have:
                        h = np.array(t)
                        assert abs(float(lat.ip(h, h)) - float(fa.nrm[0])) < 1e-3
                        have[t] = c
                        todo.append((t, c))
            self.ops += [(np.array(r), ipy(r), x) for r, x in have.items()]
        for r, _, x in self.ops:  # each operator shifts the weight by its root
            i, j = np.nonzero(np.abs(x) > 1e-9)
            assert np.array_equal(g.high[i], g.high[j] + r)
        roots = {tuple(r.tolist()) for r, _, _ in self.ops}
        inside = [tuple(r.tolist()) for r in f.roots if all(abs(float(lat.ip(r, z))) < 1e-3 for z in f.sm)]
        assert len(inside) == 2 * len(roots) and all(r in roots or tuple(-v for v in r) in roots for r in inside)

    def root_charge(self, r, chi, n):
        """Charge of a root: read from any pair of components it joins."""
        i, j = (int(v[0]) for v in np.nonzero(np.abs(r[2]) > 1e-9))
        return int(np.dot(self.g.co[i] - self.g.co[j], np.array(chi, object))) % n

    def ranks(self, chi, n, rng):
        g = self.g
        on = [j for j in g.s if int(np.dot(g.co[j], np.array(chi, object))) % n == 0]
        v = np.zeros(self.n, complex)
        v[on] = rng.normal(size=len(on)) + 1j * rng.normal(size=len(on))
        ch = [(r, y, x if y > 0 else x.T) for r, y, x in self.ops if y]
        up, dn = np.array([x @ v for *_, x in ch]), np.array([x.T @ v for *_, x in ch])
        rk = lambda a: int(np.linalg.matrix_rank(a, tol=1e-8))  # noqa: E731
        return {"vectors": len(ch), "charges": [self.root_charge(o, chi, n) * (1 if o[1] > 0 else -1) % n for o in self.ops if o[1]],
                "plus": rk(up), "minus": rk(dn), "either": rk(np.hstack([up, dn.conj()]))}

    def point(self, chi, n, starts=20):
        """D = 0 on the invariant fields: residual, unbroken generators beyond the Cartan part (real dimension), massless vectors with hypercharge."""
        g = self.g
        on = [k for k, j in enumerate(g.s) if int(np.dot(g.co[j], np.array(chi, object))) % n == 0]
        idx = [g.s[k] for k in on]
        a, b = g.A[:, on], g.b / np.abs(g.b).max()
        sub = [x[np.ix_(idx, idx)] for _, y, x in self.ops if not y]
        sub = [x for x in sub if np.abs(x).max() > 1e-9]
        m = len(on)

        def res(z):
            v = z[:m] + 1j * z[m:]
            off = [v.conj() @ x @ v for x in sub]
            return np.r_[a @ abs(v) ** 2 - b, np.real(off), np.imag(off)]

        def jac(z):
            v = z[:m] + 1j * z[m:]
            rows = [np.c_[2 * a * z[:m], 2 * a * z[m:]]]
            re, im = [], []
            for x in sub:
                p, q = x @ v, v.conj() @ x
                re.append(np.r_[(p + q).real, (-1j * p + 1j * q).real])
                im.append(np.r_[(p + q).imag, (-1j * p + 1j * q).imag])
            return np.vstack([*rows, *([np.array(re), np.array(im)] if sub else [])])

        best = None
        for s in range(starts):
            r = least_squares(res, np.random.default_rng(s).normal(size=2 * m), jac=jac, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000)
            if r.cost < 1e-24:
                best = r.x
                break
            best = r.x if best is None else best
        v = np.zeros(self.n, complex)
        v[idx] = best[:m] + 1j * best[m:]
        rows = [1j * np.array(q) * v for q in full_cartan(g)]
        for _, _, x in self.ops:
            rows += [(x + x.T) @ v, 1j * (x - x.T) @ v]
        rows = np.array(rows)
        sv = np.linalg.svd(np.c_[rows.real, rows.imag], compute_uv=False)
        ch = [x if y > 0 else x.T for _, y, x in self.ops if y]
        up, dn = (np.linalg.svd(np.array([w @ v for w in q]), compute_uv=False) if q else np.zeros(0) for q in (ch, [x.T for x in ch]))
        rk = int((sv > 1e-7).sum())
        return {"fields": m, "D residual": float(np.abs(res(best)).max()), "generators": len(rows), "broken": rk, "unbroken": len(rows) - rk, "smallest nonzero, largest zero": [float(sv[rk - 1]), float(sv[rk]) if rk < len(sv) else 0.0],
                "singular values of X v (6Y = +6)": np.round(up, 6).tolist(), "of X^+ v": np.round(dn, 6).tolist()}


def full_cartan(g):
    """Charges of all components under a basis of the Cartan directions seen by the components without colour and weak charge."""
    x = (g.high @ g.f.lat.gram).astype(float) / rf.en.U
    ids = [i for i, t in enumerate(g.type) if t[:3] == (0, 0, 0)]
    _, s, vt = np.linalg.svd(x[ids], full_matrices=False)
    k = int((s > 1e-8 * s[0]).sum())
    return (x @ vt[:k].T).T


def parities(g):
    """Matter parities: order 2, W neutral, three equal families, every pair (eaten fields left in) allowed a mass."""
    eat, ety = g.eat, g.eat_type
    g.eat, g.eat_type = np.zeros((0, len(g.div)), object), []
    out = []
    for chi in (np.array(v, dtype=object) for z in g.scan(2) for v in z.tolist()):
        if int(np.dot(g.w, chi)) % 2:
            continue
        for o in g.test([(chi, 2)]) or []:
            if not any(o[k] for k in ("udd", "QLd", "LLe", "LHu")) and all(len(set(o["phases"][k])) == 1 for k in ("Q", "u", "d", "L", "e")):
                out.append([int(v) for v in chi])
                break
    g.eat, g.eat_type = eat, ety
    return out


def main(defs, gold, out, order="3"):
    guard(119)
    n = int(order)
    with open(defs, encoding="utf8") as fo:
        m = json.load(fo)["models"][0]
    f = rf.load(defs, 0, *m["engine (order of planes, torsion)"])
    g = ps.Group(f)
    h = Hidden(f, g)
    res = {"key": m["key"], "order": n, "roots (6Y)": [y for _, y, _ in h.ops], "classes": []}
    if n == 3:
        with open(gold, encoding="utf8") as fo:
            cls = json.load(fo)["classes"]
    else:
        seen = {}
        for chi in parities(g):
            on = [k for k, j in enumerate(g.s) if int(np.dot(g.co[j], np.array(chi, object))) % n == 0]
            z = linprog(np.zeros(len(on)), A_eq=g.A[:, on], b_eq=g.b, bounds=(0, None), method="highs")
            seen.setdefault((len(on), z.status == 0, int(np.linalg.matrix_rank(g.A[:, on], tol=1e-7)) == g.r), []).append(chi)
        cls = [{"kind": "matter parity", "invariant": a, "Cartan D = 0 possible": b, "every U(1) can break": c, "all": v} for (a, b, c), v in sorted(seen.items())]
    rng = np.random.default_rng(7858)
    tot = Counter()
    for c in cls:
        rk = Counter()
        for chi in c["all"]:
            r = h.ranks(chi, n, rng)
            rk[r["plus"], r["minus"], r["either"]] += 1
        keep = {k: c[k] for k in ("kind", "invariant", "Cartan D = 0 possible", "every U(1) can break")}
        r = keep | {"characters": len(c["all"]), "vectors": r["vectors"], "generic rank (plus, minus, either): characters": {str(k): v for k, v in rk.items()}}
        if c["Cartan D = 0 possible"] and c["every U(1) can break"]:
            tot["flat"] += len(c["all"])
            tot["all vectors massive with D = 0 not excluded"] += sum(v for k, v in rk.items() if min(k[:2]) == r["vectors"])
            tot["all vectors massive if D = 0 is given up"] += sum(v for k, v in rk.items() if k[2] == r["vectors"])
            r["point"] = {"chi": c["all"][0]} | h.point(c["all"][0], n)
        res["classes"].append(r)
        print(json.dumps(r), flush=True)
    res["summary"] = {"characters": sum(len(c["all"]) for c in cls), **tot}
    print(m["key"], res["summary"], f"{cm.memory():.0f} MB")
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, indent=1)
        fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
