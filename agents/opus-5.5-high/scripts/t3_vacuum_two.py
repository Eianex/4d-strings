# ruff: noqa: E501, E741, E731, B007
"""Protection of W by two characters: a gauge symmetry of order p with an R symmetry of order 3 (task t3-vacuum).

A set S of neutral fields is protected to every order iff W and W - x (x neutral, not in S) are outside the lattice of S and the picture-changing roots.
Then S lies in the kernel of a character of order 3^k with chi(W) != 1.  Order 3 alone: t2_vacuum_scan.py.  Here:
  kernels(p): every element of order p of the torus felt by the neutral fields (chi(W) = 1); its fixed fields K, one per signature under the Weyl group
              (number of fields, roots and sectors, and cubic sums of the inner products), kept if D = 0 on the torus is possible with full rank.
  scan:       on the lattice of K all R characters of order 3 (this contains the order 9 ones when p = 3).  n_F <= MAX_NF, n_D >= 0, D = 0 on the torus, full rank.
Run: python FILE TABLE BINARY P MAX_NF OUT.json [SECONDS] [FIRST KERNEL]
"""

import itertools
import json
import subprocess
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from t2_vacuum import Model, hnf
from t2_vacuum_scan import coords


def nullp(rows, n, p):
    piv, red = [], []
    for r in rows:
        r = [x % p for x in r]
        for c, q in zip(piv, red, strict=True):
            r = [(x - r[c] * y) % p for x, y in zip(r, q, strict=True)] if r[c] else r
        c = next((i for i in range(n) if r[i]), None)
        if c is None:
            continue
        iv = pow(r[c], -1, p)
        r = [x * iv % p for x in r]
        red = [[(x - q[c] * y) % p for x, y in zip(q, r, strict=True)] for q in red] + [r]
        piv.append(c)
    out = []
    for f in range(n):
        if f not in piv:
            y = [0] * n
            y[f] = 1
            for c, q in zip(piv, red, strict=True):
                y[c] = -q[f] % p
            out.append(y)
    return out


def dot(a, b, p):
    return sum(x * y for x, y in zip(a, b, strict=True)) % p


class Torus:
    def __init__(self, m):
        self.m, self.ne = m, list(m.ne)
        u, s, vt = np.linalg.svd(m.q[self.ne] @ np.linalg.cholesky(m.gi), full_matrices=False)
        self.k = int((s > 1e-7).sum())
        self.q = m.q[self.ne] @ np.linalg.cholesky(m.gi) @ vt[: self.k].T
        self.t = np.array([m.t[i] for i in self.ne])
        self.hidden = [r for r, x in zip(m.gauge, m.glab, strict=True) if not any(x)]
        self.cuts = []

    def alive(self, on):
        """Fields of the boolean mask that take part in a positive relation, if they have full rank; else None (with a certificate kept as a cut)."""
        if any(not (on & c).any() for c in self.cuts):
            return None
        i = np.flatnonzero(on)
        x, k = self.q[i], self.k
        ev, v = np.linalg.eigh(x.T @ x)
        if ev[0] < 1e-9:
            self.cuts.append(np.abs(self.q @ v[:, 0]) > 1e-7)
            return None
        r = linprog(np.zeros(2 * k), A_ub=np.c_[-x, x], b_ub=np.zeros(len(x)), A_eq=[np.r_[x.sum(0), -x.sum(0)]], b_eq=[1], bounds=(0, None), method="highs")
        if r.status != 0:
            return i
        # some fields are forced off: keep the largest set that can be on
        lam = r.x[:k] - r.x[k:]
        sub = on & (np.abs(self.q @ lam) < 1e-7)
        if not sub.any() or np.linalg.matrix_rank(self.q[sub], tol=1e-7) < k:
            self.cuts.append(self.q @ lam < -1e-7)
            return None
        return self.alive(sub)

    def lattice(self, idx):
        h = hnf([self.m.v[self.ne[i]] for i in idx] + self.m.R + [self.m.W])
        return h, coords(h, self.m.W), [coords(h, r) for r in self.m.R]

    def kernels(self, p):
        idx = range(len(self.ne))
        h, w, rc = self.lattice(idx)
        n = len(h)
        z = nullp([*rc, w], n, p)
        f = np.array([[dot(a, coords(h, self.m.v[self.ne[i]]), p) for i in idx] for a in z], dtype=np.int16)
        g = [c for c in (coords(h, r) for r in self.hidden) if c is not None]
        gm = np.array([[dot(a, c, p) for c in g] for a in z], dtype=np.int16)
        inv = np.round(((self.q @ self.q.T) ** 3).sum(1) * 1000).astype(np.int64)
        d = len(z)
        lo = min(d, {2: 14, 3: 9}.get(p, 6))
        a = np.array(list(itertools.product(range(p), repeat=lo)), dtype=np.int16)
        seen, sig, out = Counter(), set(), []
        for hi in itertools.product(range(p), repeat=d - lo):
            first = next((x for x in hi if x), 1)
            if first != 1:  # chi and its powers have the same kernel
                continue
            b = (a @ f[:lo] + (np.array(hi, dtype=np.int16) @ f[lo:] if d > lo else 0)) % p == 0
            cnt = b.sum(1)
            ok = np.flatnonzero((cnt > self.k) & (cnt < len(self.ne)))
            if not len(ok):
                continue
            b = b[ok]
            rb = ((a[ok] @ gm[:lo] + (np.array(hi, dtype=np.int16) @ gm[lo:] if d > lo else 0)) % p == 0).sum(1)
            key = np.c_[cnt[ok], rb, b @ (np.arange(1, 5) == self.t[:, None]).astype(np.int64), b @ inv]
            for i, kk in enumerate(map(tuple, key.tolist())):
                seen[kk] += 1
                if seen[kk] > 6:
                    continue
                x = self.q[b[i]]
                s = kk + (tuple(np.sort(np.round(((x @ x.T) ** 3).sum(1), 3))),)
                if s in sig:
                    continue
                sig.add(s)
                al = self.alive(b[i])
                if al is not None:
                    out.append([int(j) for j in np.flatnonzero(b[i])])
        print("order", p, "elements", p**d, "| cheap signatures", len(seen), "| signatures tested", len(sig), "| kernels with full rank and D = 0", len(out), Counter(map(len, out)).most_common(8), flush=True)
        return sorted(out, key=lambda x: -len(x))

    def rscan(self, idx, binary, max_nf):
        """R characters of order 3 on the lattice of the fields idx: stable sets [(counts, fields on)]."""
        h, w, rc = self.lattice(idx)
        n = len(h)
        b = next((x for x in nullp(rc, n, 3) if dot(x, w, 3)), None)
        if b is None:
            return 0, []
        b = b if dot(b, w, 3) == 1 else [2 * x % 3 for x in b]
        z = nullp([*rc, w], n, 3)
        f = [coords(h, self.m.v[self.ne[i]]) for i in idx]
        g = [c for c in (coords(h, r) for r in self.hidden) if c is not None]
        with tempfile.NamedTemporaryFile("w", suffix=".txt") as t:
            t.write(f"{len(z)} {len(f)} {len(g)}\n" + "".join(" ".join(str(dot(a, x, 3)) for x in f + g) + "\n" for a in [*z, b]))
            t.flush()
            o = subprocess.run([binary, t.name, str(self.k + 1), str(max_nf), "1"], capture_output=True, text=True, check=True).stdout.splitlines()
        mat = np.array([[dot(a, x, 3) for x in f] for a in [*z, b]], dtype=np.int16)
        out, ix = [], np.array(idx)
        for line in o:
            p = (np.frombuffer(line[: len(z)].encode(), dtype=np.uint8).astype(np.int16) - 48) @ mat[:-1] + mat[-1]
            on = np.zeros(len(self.ne), bool)
            on[ix[p % 3 == 0]] = True
            al = self.alive(on)
            if al is not None:
                out.append((line[len(z) + 1 :], [self.ne[i] for i in al]))
        return len(o), out


if __name__ == "__main__":
    mo = Torus(Model(sys.argv[1]))
    p, mx, limit = int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[6]) if len(sys.argv) > 6 else 1e9
    t0 = time.time()
    ker = mo.kernels(p)
    print(round(time.time() - t0), "s", flush=True)
    res, tot, n = [], 0, 0
    start = int(sys.argv[7]) if len(sys.argv) > 7 else 1
    for n, k_ in enumerate(ker, 1):
        if n < start:
            continue
        a, r = mo.rscan(k_, sys.argv[2], mx)
        tot += a
        if r:
            c = Counter(x for x, _ in r)
            print("kernel", n, "fields", len(k_), "candidates", a, "stable", len(r), c.most_common(4), round(time.time() - t0), "s", flush=True)
            one = {}
            for x, s in r:
                one.setdefault((x, len(s)), s)
            res += [(p, k_, x, s) for (x, _), s in one.items()]
            Path(sys.argv[5]).write_text(json.dumps(res))
        if time.time() - t0 > limit:
            print("time")
            break
    print("kernels scanned", n, "of", len(ker), "| candidates by count", tot, "| stable sets kept", len(res), round(time.time() - t0), "s")
    Path(sys.argv[5]).write_text(json.dumps(res))
