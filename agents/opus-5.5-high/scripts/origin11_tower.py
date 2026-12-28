# ruff: noqa: E501, E731, E741
r"""Neutral fields of the (0,2) family along the ray, by symmetry and with an exactly nilpotent truncated supercharge (task origin-11, step 1).

C: x_i -> x_(i+1).  The truncated Q of origin11_susy.py has Q^2 = 0 only when the cut goes to infinity.  Here Q is replaced by the nearest nilpotent matrix
(Newton steps dQ = -Q^+ Lap^-1 Q^2, Lap = {Q, Q^+}); the identity is then an exact zero mode and {Q, Q^+} / 3 gives the weights h = hbar.
"""
import sys

import numpy as np
import scipy.linalg as sl
import scipy.sparse as sp
from origin11_susy import Susy


class Tower(Susy):
    def __init__(self, name, cut, om, spin=0):
        self.om = om
        super().__init__(name, cut, spin)
        n = self.n
        self.S = {c: x for c in range(-3, 6) for x in [self.space(c)] if x[1]}
        self.cs = sorted(self.S)
        self.sign()
        self.U = {c: self.orbits(c) for c in self.cs}
        dt = float if abs(np.imag(om)) < 1e-12 else complex
        self.Q0, self.V = {}, {}
        first = [0, n]
        for c in self.cs[:-1]:
            A, B = self.S[c], self.S[c + 1]
            M = [np.zeros((self.U[c + 1].shape[1], self.U[c].shape[1]), dt) for _ in "ab"]
            for a, b, d, L, R in self.some(A, B, first):
                na, nb = a[3][0] * a[3][1], b[3][0] * b[3][1]
                K = np.kron(L if d else np.eye(a[3][0]), R)
                ub, ua = self.U[c + 1][b[0]:b[0] + nb], self.U[c][a[0]:a[0] + na]
                jb, ja = np.unique(ub.indices), np.unique(ua.indices)
                M[int(d)][np.ix_(jb, ja)] += n * (ub[:, jb].conj().T @ (ua[:, ja].T @ K.T).T)
            self.Q0[c], self.V[c] = M

    def some(self, A, B, which):
        q = self.q
        self.q = [q[i] for i in which]
        t = self.charge(A, B)
        self.q = q
        return t

    def charge(self, A, B):
        if self.n == 4 and not hasattr(self, "good"):
            r = np.sqrt(0.5)
            self.fr = np.array([[0.5, -0.5, 0.5, -0.5], [r, 0, -r, 0], [0, r, 0, -r]])
            self.good = True
        return super().charge(A, B) if hasattr(self, "S") else []

    def turn(self, a):
        n = self.n
        return tuple(a[(i - 1) % n] for i in range(n)) + tuple(a[n + (i - 1) % n] for i in range(n))

    def sign(self):
        """Signs s(a) with C |a> = s(a) |turn a> commuting with every operator."""
        allm = {a: c for c in self.cs for a in self.S[c][0]}
        nb = {}
        for a in allm:
            for k, (o, _) in enumerate(self.q):
                b = tuple(x + y for x, y in zip(a, o, strict=True))
                if b in allm:
                    t = self.q[(k // self.n) * self.n + (k + 1) % self.n][0]
                    e = self.eps(o, a) * self.eps(t, self.turn(a))
                    nb.setdefault(a, []).append((b, e))
                    nb.setdefault(b, []).append((a, e))
        root = tuple([0] * 2 * self.n)
        s, st = {root: 1}, [root]
        while st:
            a = st.pop()
            for b, e in nb.get(a, []):
                if b not in s:
                    s[b] = s[a] * e
                    st.append(b)
                assert s[b] == s[a] * e, "no such symmetry"
        self.sg = s
        self.lost = len(allm) - len(s)

    def orbits(self, c):
        """Isometry onto C = om (columns: orbits of signed basis states)."""
        n, (blk, N) = self.n, self.S[c]
        to, sg = np.zeros(N, int), np.zeros(N)
        FL, FR = self.F, self.FR
        pos = lambda F: [{s: i for i, s in enumerate(l)} for l in F.lv]
        if not hasattr(self, "pl"):
            self.pl, self.pr = pos(FL), pos(FR)
            # frame: axis 0 -> - axis 0, axis 1 -> axis 2, axis 2 -> - axis 1
            cnt = lambda F, u: len(F.parts[u[0]][u[1]])
            self.tl = [([self.pl[l][(s[0], s[2], s[1])] for s in FL.lv[l]], [(-1) ** (cnt(FL, s[0]) + cnt(FL, s[2])) for s in FL.lv[l]]) for l in range(len(FL.lv))]
            self.tr = [[self.pr[l][tuple(s[(i - 1) % n] for i in range(n))] for s in FR.lv[l]] for l in range(len(FR.lv))]
        for a, la in blk.items():
            lb = {x[1]: x for x in blk[self.turn(a)]}
            for o, nl, nr, sh in la:
                p = lb[nl][0]
                il, el = self.tl[nl]
                ir = np.array(self.tr[nr])
                to[o:o + sh[0] * sh[1]] = (p + np.array(il)[:, None] * sh[1] + ir[None]).ravel()
                sg[o:o + sh[0] * sh[1]] = self.sg.get(a, 1) * np.repeat(el, sh[1])
        done, rows, cols, val, k = np.zeros(N, bool), [], [], [], 0
        for i in range(N):
            if done[i]:
                continue
            j, v, w = i, 1.0, {}
            for _ in range(8):
                w[j] = w.get(j, 0) + v
                done[j] = True
                v = v * sg[j] * np.conj(self.om)
                j = to[j]
            nm = np.sqrt(sum(abs(x) ** 2 for x in w.values()))
            if nm > 1e-9:
                for r, x in w.items():
                    rows.append(r)
                    cols.append(k)
                    val.append(x / nm)
                k += 1
        val = np.array(val)
        return sp.csr_matrix((val if np.iscomplexobj(self.om) else val.real, (rows, cols)), shape=(N, k))

    def nil(self, Q, steps=9, tol=1e-9, log=False):
        cs = sorted(Q)
        f = lambda: max(np.abs(Q[c + 1] @ Q[c]).max() for c in cs[:-1])
        for it in range(steps):
            r = f()
            if log:
                print("    step", it, f"{r:.2e}", flush=True)
            if r < tol:
                break
            D = {}
            for c in cs[:-1]:
                L = Q[c + 1] @ Q[c + 1].conj().T
                if c + 2 in Q:
                    L += Q[c + 2].conj().T @ Q[c + 2]
                L[np.diag_indices_from(L)] += 1e-9
                D[c] = Q[c + 1].conj().T @ sl.solve(L, Q[c + 1] @ Q[c], assume_a="pos", overwrite_a=True)
            for c in D:
                Q[c] = Q[c] - D[c]
        return Q, f()

    def follow(self, g, step=0.1):
        """Nilpotent Q at coupling g, followed from the last one in small steps (this keeps the zero modes of g = 0)."""
        if not hasattr(self, "last"):
            self.last = 0.0, {c: x + 0.0 * g for c, x in self.Q0.items()}
        g0, Q = self.last
        m = max(1, int(np.ceil(abs(g - g0) / step - 1e-9)))
        for _ in range(m):
            Q, r = self.nil({c: Q[c] + (g - g0) / m * self.V[c] for c in Q})
        self.last = g, Q
        return Q, r

    def spec(self, g, k=8, fix=True):
        r = 0
        if fix:
            Q, r = self.follow(g)
        else:
            Q = {c: self.Q0[c] + g * self.V[c] for c in self.Q0}
        H = Q[0].conj().T @ Q[0]
        if -1 in Q:
            H = H + Q[-1] @ Q[-1].conj().T
        return sl.eigh(H, eigvals_only=True, subset_by_index=[0, min(k, len(H)) - 1]) / 3, r


if __name__ == "__main__":
    cut, om, ph = float(sys.argv[1]), complex(sys.argv[2]), float(sys.argv[3])
    if om.imag == 0:
        om = om.real
    r = Tower("four", cut, om, int(sys.argv[5]) if len(sys.argv) > 5 else 0)
    print("cut", cut, "C =", om, "states", {c: u.shape[1] for c, u in r.U.items()}, "unlinked momenta", r.lost, flush=True)
    for x in sys.argv[4].split(","):
        g = float(x) * (np.exp(2j * np.pi * ph) if ph else 1.0)
        a, _ = r.spec(g, fix=False)
        b, res = r.spec(g)
        print(f"|g| {float(x):.2f} raw", np.round(a, 4), "nilpotent", np.round(b, 4), f"Q^2 {res:.0e}", flush=True)
