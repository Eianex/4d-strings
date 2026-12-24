"""D-flat vevs of the Standard Model singlets in the models of det 192, with the whole group.

The massless fields of a model are weight states |p>, p^2 = 2, of the level-1 group with roots a:
E_a |p> = exp(i pi B(a, p)) |p + a>, B the lower triangle of the Gram matrix of L'. Standard Model
generators of level 2 are E_a + E_a' over the two halves. Steps:
  1. true singlets: vectors of zero Standard Model weight killed by the raising operators
     (a state of zero weight can belong to an octet or a triplet: those are left out);
  2. D = 0 for all the gauge generators, abelian or not, with the Fayet-Iliopoulos term of the
     anomalous U(1): sum |v|^2 p + kappa T = 0, T = sum of p over left-handed fermions, kappa > 0;
  3. dimension of the unbroken algebra {X : X v = 0} at that point (12 for the Standard Model) and
     at a random vector of singlets.
F = 0 is not looked at. The size of kappa is scaled out.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE DIR FILE_OF_index_audit_y [row ...]
"""

import json
import sys
import time

import index_audit_y as iy
import numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix


class Fields:
    def __init__(self, d, row):
        self.x = x = iy.Hit(d, row)
        self.y = x.y(np.array(row["F"])) if "F" in row else np.array(row["Y"])
        lift = iy.Hit.lift
        b = (lift.big @ lift.proj22) * iy.FLAT
        g = np.round(b @ b.T)
        low, inv = np.tril(g, -1), np.linalg.inv(b)
        n = np.round(x.n).astype(int)
        self.p = np.repeat(x.q, n, 0)
        sec = np.repeat(x.sec, n)
        copy = np.concatenate([np.arange(k) for k in n])
        keys = iy.r22.whole(self.p @ (36 * x.lat.b.T))
        # equal charges in one sector are different fields: number them
        seen, tag = {}, []
        for s, k in zip(sec, map(bytes, keys), strict=True):
            seen[s, k] = seen.get((s, k), -1) + 1
            tag.append(seen[s, k])
        self.at = {(s, k, c): i for i, (s, k, c) in enumerate(zip(sec, map(bytes, keys), tag,
                                                                 strict=True))}
        assert len(self.at) == len(self.p) and len(copy) == len(tag)
        self.roots, self.e = x.roots, []
        c = self.p @ inv
        for r in x.roots:
            kr = iy.r22.whole(r[None] @ (36 * x.lat.b.T))[0]
            ph = np.exp(1j * np.pi * (c @ low.T @ np.round(r @ inv)))
            to = np.flatnonzero(np.abs(self.p @ r + 1) < 1e-4)
            j = [self.at[sec[i], bytes(keys[i] + kr), tag[i]] for i in to]
            self.e.append(coo_matrix((ph[to], (j, to)), shape=(len(self.p),) * 2).tocsr())
        self.trace = self.p.sum(0)

    def algebra_defect(self, count=60):
        """[E_a, E_b] is E_(a+b) up to a sign, or 0 (random pairs)."""
        rng, worst = np.random.default_rng(1), 0.
        r = self.roots
        for i, j in rng.integers(0, len(r), (count, 2)):
            m = self.e[i] @ self.e[j] - self.e[j] @ self.e[i]
            k = np.flatnonzero(np.abs(r - r[i] - r[j]).max(1) < 1e-5)
            if len(k):
                t = self.e[k[0]]
                z = (t.conj().multiply(m)).sum() / max(1, t.nnz)
                worst = max(worst, abs(abs(z) - 1), abs(m - z * t).max())
            elif np.abs(r[i] + r[j]).max() > 1e-5:
                worst = max(worst, abs(m).max() if m.nnz else 0.)
        return worst

    def singlets(self, row):
        """Orthonormal basis (columns) of the true Standard Model singlets."""
        x, col, w = self.x, row["colour"], row["weak"]
        sm = np.vstack([x.co, self.y])
        z = np.flatnonzero(np.abs(self.p @ sm.T).max(1) < 1e-4)
        ups = [sum(self.e[col[i + 2 * k]] for k in range(len(col) // 2)) for i in (0, 1)]
        ups.append(sum(self.e[k] for k in w))
        neg = [int(np.abs(self.roots + r).max(1).argmin()) for r in self.roots]
        ups += [u.conj().T for u in ups]                     # lowering operators (E_-a = E_a^+)
        assert all(np.abs(self.roots[i] + self.roots[neg[i]]).max() < 1e-6 for i in range(len(neg)))
        m = sum((u[:, z].conj().T @ u[:, z]).toarray() for u in ups)
        s, v = np.linalg.eigh(m)
        assert not ((s > 1e-9) & (s < 1e-3)).any()
        out = np.zeros((len(self.p), int((s < 1e-9).sum())), complex)
        out[z] = v[:, s < 1e-9]
        return out, len(z)

    def unbroken(self, v):
        """Dimension of {X in the complex algebra: X v = 0} and the gap in the singular values."""
        m = [self.p[:, i] * v for i in range(22)] + [e @ v for e in self.e]
        s = np.linalg.svd(np.array(m).T, compute_uv=False, full_matrices=False)
        s = np.concatenate([s, np.zeros(max(0, len(m) - len(s)))])
        k = int((s < 1e-5 * s[0]).sum())
        return k, float(s[-k - 1] / s[0]) if k < len(s) else 0.

    def flat(self, b, tries=6, seed=0):
        """Least sum D^2 over v = b c with the Fayet-Iliopoulos term: (value, v)."""
        rng, best = np.random.default_rng(seed), (9., None)
        t = -self.trace
        size = np.linalg.norm(t)
        t = t / size if size > 1e-6 else t * 0
        n, up = b.shape[1], [e for e, r in zip(self.e, self.roots, strict=True)
                             if r @ iy.sn.GEN > 0]
        zero = size < 1e-6

        def f(c):
            v = b @ (c[:n] + 1j * c[n:])
            d = self.p.T @ np.abs(v)**2 - t
            val, g = d @ d, 4 * (self.p @ d) * v
            for e in up:
                ev = e @ v
                z = np.vdot(v, ev)
                val += 2 * abs(z)**2
                g = g + 4 * (np.conj(z) * ev + z * (e.conj().T @ v))
            if zero:
                k = np.vdot(v, v).real - 1
                val, g = val + k**2, g + 4 * k * v
            g = b.conj().T @ g
            return val, np.concatenate([g.real, g.imag])
        for _ in range(tries):
            r = minimize(f, rng.normal(size=2 * n) * .1, jac=True, method="L-BFGS-B", options={
                "maxiter": 6000, "maxfun": 9000, "ftol": 1e-30, "gtol": 1e-13})
            if r.fun < best[0]:
                best = r.fun, b @ (r.x[:n] + 1j * r.x[n:])
            if best[0] < 1e-18:
                break
        return best


def after(x, y):
    """Net content and pairs once the broken generators have eaten their chiral multiplets:
    massless content - adjoint of the group + adjoint of the Standard Model."""
    a, b, w = x.co
    sm = np.linalg.inv(x.co @ x.co.T) @ x.co                      # dual basis: Dynkin labels
    c = np.array([[2, -1, 0], [-1, 2, 0], [1, 1, 0], [0, 0, 2]]) @ sm
    q = np.vstack([x.q, x.roots, c, -c])
    n = np.concatenate([x.n, -np.ones(len(x.roots)), np.ones(8)])
    c = x.content(y, q, n)
    bar = iy.ly.bar
    pairs = {}
    for t in c:
        if t >= bar(t) and t[:3] != (0, 0, 0) or t[:3] == (0, 0, 0) and t[3] > 0:
            pairs[str(t)] = int(c[t] if t == bar(t) else min(c[t], c.get(bar(t), 0)))
    return iy.ly.families(iy.ly.net(c)), {k: v for k, v in sorted(pairs.items()) if v}


def main(d, path, todo):
    rows = [json.loads(z) for z in open(path) if z.startswith('{"type')]
    for i in todo or range(len(rows)):
        row, t0 = rows[i], time.time()
        f = Fields(d, row)
        b, zero = f.singlets(row)
        v = b @ (np.random.default_rng(5).normal(size=(b.shape[1], 2)) @ [1, 1j])
        val, w = f.flat(b)
        print(json.dumps({"row": i, "model": f"{row['type']}:{row['class']}", "levels":
            row["levels"], "group": row["group"], "kY": row["kY"], "algebra defect": round(float(
                f.algebra_defect()), 9), "zero weights": zero, "singlets": b.shape[1],
            "unbroken, all singlets": f.unbroken(v), "least sum D^2": float(val),
            "unbroken at D = 0": f.unbroken(w) if val < 1e-12 else None,
            "three families, pairs after breaking": after(f.x, f.y),
            "anomalous U(1)": round(float(np.linalg.norm(f.trace)), 3)}),
            round(time.time() - t0, 1), "s", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], [int(z) for z in sys.argv[3:]])
