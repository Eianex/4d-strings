# ruff: noqa: E501, E702, E731, E741, B023
"""build-n30: the point N30 of 9:0 with the size of each of its 30 fields taken from D = 0 and F = 0 (D20=9 in the environment)

needs build_nine.py, build_nu20.py, build_pot20.py (branch build-nosusytop) on PYTHONPATH, local/nine/N30.pkl
A product of large fields counts with its own sizes: field k is worth t phi_k / rms(phi), t the common size; x = exp(-1) in build_nu20, so that its power n is -log(product).
zeros MANY           : zeros of D and F with S on, from MANY random starts, all kept; to local/nine/n30_zeros.pkl
higgs                : the doublets: tree-level mass of H_L, one-loop term H_L H_L that joins its two doublets
run FIRST LAST T MR SEEDS : for each zero: forces, nine masses, mixings, neutrinos, new quarks; to local/nine/n30_T.pkl
show T               : medians and spread over the zeros
"""
import os
import pickle
import sys
from time import time

import build_nine as N
import build_nu20 as U
import numpy as np
from build_nolock_hand import MS

p, g = N.p, N.g
ON, BR = ([int(i) for i in z] for z in pickle.load(open(os.environ.get("POINT", "local/nine/N30.pkl"), "rb"))[:2])
SJ = [int(i) for i in N.Js]
E1 = float(np.exp(-1))
OFF = 1e9


class Values(U.Rules):
    """Rules of build_nu20 with a size for each large field"""
    size = None                                                             # {field: size}

    def __init__(self, on, br):
        super().__init__(on, br)
        ef = -np.log(np.array([self.size[int(i)] for i in self.on]))
        self.far = 5 * float(np.median(ef))                                 # products allowed by charge beyond those counted
        row = np.c_[U.HL(-p.b[self.on]), -p.br[self.on]]
        self.T, self.eT = self.table(row, ef, U.MOST)
        self.any, self.eA = self.table(np.vstack([row, -row]), np.r_[ef, ef], 3)

    @staticmethod
    def table(row, ef, most):
        """for each total (left, right) of n fields the largest product"""
        T, L = [np.zeros((1, 10), np.int64)], [np.zeros(1)]
        for _ in range(most):
            z, e = (T[-1][:, None] + row[None]).reshape(-1, 10), (L[-1][:, None] + ef[None]).ravel()
            o = np.argsort(e, kind="stable"); z, e = z[o], e[o]
            k = np.unique(np.c_[z[:, 0], U.HR(z[:, 1:])], axis=0, return_index=True)[1]
            z, e = z[k], e[k]
            o = np.argsort(z[:, 0], kind="stable"); T.append(z[o]); L.append(e[o])
        return T, L

    def most(self, T, L, a, r, c, test):
        a, r, out = a + U.HL(c[0])[0], r + c[1], np.full(len(a), OFF)
        for n, (t, e) in enumerate(zip(T, L, strict=True)):
            i, j = np.searchsorted(t[:, 0], -a, "left"), np.searchsorted(t[:, 0], -a, "right")
            w = np.repeat(np.arange(len(a)), j - i)
            if len(w):
                k = np.concatenate([np.arange(x, y) for x, y in zip(i, j, strict=True) if y > x])
                ok = test(n, t[k, 1:] + r[w])
                np.minimum.at(out, w[ok], e[k][ok])
        return out

    def tree(self, a, r, c, extra):
        return self.most(self.T, self.eT, a, r, c, lambda n, y: U.pictures(-y, n + extra - 1) if n + extra else np.zeros(len(y), bool))

    def loop(self, a, r, c, extra):
        x = self.most(self.any, self.eA, a, r, c, lambda n, y: np.isin(U.HR(y), U.TWO[n + extra + 1]) if n + extra < 3 else np.ones(len(y), bool))
        return np.where(x < OFF, x, self.far)

    def sizes(self, q, r, higgs=0):
        q, r = np.atleast_2d(q), np.atleast_2d(r)
        a, b, h = U.HL(q), U.HR(r), r[:, 6:].sum(1)
        out = [[] for _ in q]
        mm = np.flatnonzero(h == 6 - 6 * higgs)
        for nb in range(3):
            for k in (0, 1):
                best = np.full(len(mm), OFF)
                for x, y in self.B[nb]:
                    best = np.minimum(best, self.tree(a[mm], r[mm], (x + k * self.S[0], y + k * self.S[1]), nb + 4 * k + higgs))
                for i, n in zip(mm, best, strict=True):
                    if n < OFF:
                        out[i].append((float(n), nb, k, 0))
        if not higgs:
            for i in np.flatnonzero(h == -6):
                z = self.one.get((int(-a[i]), int(-b[i])))
                if z:
                    j = next((j for j in self.on if int(U.HL(p.b[j])[0]) == int(-a[i]) and int(U.HR(p.br[j])[0]) == int(-b[i])), None)
                    out[i].append((-float(np.log(self.size[int(j)])) if z[0] and j is not None else 0., z[1], 0, 0))
        num = {k: self.number(q + k * self.S[0], r + k * self.S[1]) for k in (0, 1, -1)}
        for k in (0, 1, -1):
            for nb in range(3):
                idx = np.flatnonzero(num[k] <= nb)
                if k:
                    idx = idx[num[0][idx] > nb]
                if not len(idx):
                    continue
                n = np.full(len(idx), OFF)
                for x, y in self.G[nb]:
                    n = np.minimum(n, self.loop(a[idx], r[idx], (x + k * self.S[0], y + k * self.S[1]), nb + 4 * abs(k) + higgs))
                for i, z in zip(idx, n, strict=True):
                    if num[k][i] == nb:
                        out[i].append((float(z), nb, abs(k), 1))
        return out


U.Rules = Values
LW = next(r for r in N.s.roots if np.abs(r - g.all[3]).max() < 1e-6)
AR = next(r for r in N.s.roots if np.abs(r - g.all[4]).max() < 1e-6)
low = lambda h, sg: p.b[h] + sg * AR


def neutral(q):
    """weak component of one leg chosen so that the product is neutral"""
    return q - np.round(q @ LW) / 2 * LW


def yukawas(P, w):
    """tree matrices of the Higgs H_L = w[196], w[170] of up and down (its partner under SU(2)_R), and the one-loop ones through the conjugate: {name: sizes}"""
    out = {}
    for nm, (A, B_, lay) in dict(up=("Q", "u", 0), down=("Q", "d", 1), lepton=("L", "e", 1)).items():
        I, K_ = U.KINDS[A][0], U.KINDS[B_][0]
        i, j = np.repeat(I, len(K_)), np.tile(K_, len(I))
        for h in w:
            f = p.b[h]
            s = next((c for c in (1, -1) if (np.abs(p.b + 0 - (f + c * AR)).max(1) < 1e-6).any()), None) if lay else 0
            d = f + s * AR if lay else f
            a = np.array([neutral(x) for x in p.f[i] + p.f[j] + d])
            out[nm, h, "tree"] = [P.R.sizes(a, p.fr[i] + p.fr[j] + p.br[h], 1)[k * len(K_):(k + 1) * len(K_)] for k in range(len(I))]
            d = p.b[h] + (0 if lay else (next(c for c in (1, -1) if (np.abs(p.b - (f + c * AR)).max(1) < 1e-6).any()) * AR))
            a = np.array([neutral(x) for x in p.f[i] + p.f[j] - d])
            out[nm, h, "conj"] = [P.R.sizes(a, p.fr[i] + p.fr[j] - p.br[h], 1)[k * len(K_):(k + 1) * len(K_)] for k in range(len(I))]
    return out


def sized(z, t):
    """sizes of the 30 fields and of S at a zero, common size t"""
    f = np.array([abs(z[i]) for i in ON]); rms = np.sqrt((f**2).mean())
    return {i: t * x / rms for i, x in zip(ON, f, strict=True)}, t * abs(z[SJ[0]]) / rms


def zeros(many="40", clock="100"):
    import build_pot20 as Q
    V = Q.Full(9); V.use = 0 * V.mu
    a, rng, t0, out = np.array([V.at[i] for i in ON + SJ]), np.random.default_rng(30), time(), []
    tried = 0
    while tried < int(many) and time() - t0 < float(clock):
        x = np.exp(rng.normal(0, .8, len(a))) * np.exp(2j * np.pi * rng.random(len(a))); x /= np.linalg.norm(x)
        h, v = Q.settle(V, a, np.r_[x.real, x.imag], total=1., tries=600)
        tried += 1
        if V.value(h) < 1e-12 and np.abs(h[a]).min() > 1e-3:
            out.append({int(V.F[i]): complex(h[i]) for i in a})
    print("starts", tried, "zeros with all the fields on", len(out), round(time() - t0), "s")
    pickle.dump(out, open("local/nine/n30_zeros.pkl", "wb"))


def sets_of(P, Y, w, t, MR, S, seeds, eps):
    """masses over 174 GeV, mixings and neutrinos (eV) for SEEDS sets of numbers of order one; the light Higgs is cos H_u + sin (conjugate of H_d), sin / cos = each of EPS"""
    pari, v, out = U.pari, MR / MS, []
    M3 = {q: U.value(P.T[q], E1, v, S) for q in "QudLe"}
    V = {k: U.value(z, E1, v, S) for k, z in Y.items()}
    NN, D = U.value(P.NN, E1, v, S), {h: U.value(P.D[h], E1, v, S) for h in w}
    num = lambda m: pari.matrix(*m.shape, [pari(repr(float(z))) for z in m.ravel()])
    for seed in range(seeds):
        R = np.random.default_rng(seed)
        rnd = lambda m: m * R.uniform(.5, 1.5, m.shape) * R.choice([-1, 1], m.shape)
        K = {}
        for q in "QudLe":
            n, c = M3[q].shape
            ker = num(rnd(M3[q]).T).matker()
            K[q] = np.linalg.qr(np.array([[float(ker[a, b]) for b in range(n - c)] for a in range(n)]))[0].T
        y = {k: rnd(z) for k, z in V.items()}
        for h in w:                                                          # the top: exactly one, no number of order one
            for i, j, z in U.TERMS:
                if z == h:
                    y["up", h, "tree"][list(U.KINDS["Q"][0]).index(i), list(U.KINDS["u"][0]).index(j)] = 1.
        mix = lambda nm, kind: sum(w[h] * y[nm, h, kind] for h in w)
        k = rnd(NN); k = np.triu(k) + np.triu(k, 1).T
        DD = K["L"] @ sum(w[h] * rnd(D[h]) for h in w)
        z = num(k).matsolve(num(DD.T))
        m = num(DD) * z; m = (m + m.mattranspose()) / 2
        nu = sorted((abs(float(q)) for q in pari.qfjacobi(m)[0]), reverse=True)
        for e in eps:
            c, s = 1 / np.hypot(1, e), e / np.hypot(1, e)
            up = K["Q"] @ (c * mix("up", "tree") + s * mix("up", "conj")) @ K["u"].T
            dn = K["Q"] @ (s * mix("down", "tree") + c * mix("down", "conj")) @ K["d"].T
            le = K["L"] @ (s * mix("lepton", "tree") + c * mix("lepton", "conj")) @ K["e"].T
            (a, mu, _), (b, md, _), (_, ml, _) = (np.linalg.svd(x) for x in (up, dn, le))
            ckm = np.abs(a.T @ b)
            out.append((e, mu, md, ml, ckm[0, 0], ckm[1, 1], ckm[2, 1], ckm[1, 0], [x * c * c * 174**2 / MS * 1e9 for x in nu]))
    return out


def run(first, last, t, seeds="4", clock="100", eps="0,1"):
    t0, t, Z = time(), float(t), pickle.load(open("local/nine/n30_zeros.pkl", "rb"))
    name = f"local/nine/n30_{t}.pkl"
    done = pickle.load(open(name, "rb")) if os.path.exists(name) else {}
    for q in range(int(first), min(int(last), len(Z))):
        if q in done:
            continue
        if time() - t0 > float(clock):
            print("stopped at", q); break
        size, S = sized(Z[q], t)
        Values.size = size
        P = U.Point(os.environ.get("POINT", "local/nine/N30.pkl"))
        f = P.forces(E1, S)
        rec = dict(S=S, size=size, miss=float(f[0]), n8=P.n8.tolist())
        if len(f) > 1:
            n = np.hypot(size[12], size[38])
            w = {196: size[12] / n, 170: -size[38] / n}
            P.neutral()
            Y = yukawas(P, w)
            rec.update(MR=float(f[1]), new=f[3]["d"][:4], w=w, sets=sets_of(P, Y, w, t, float(f[1]), S, int(seeds), [float(e) for e in eps.split(",")]))
        done[q] = rec
        pickle.dump(done, open(name, "wb"))
        if len(f) > 1:
            m = np.median([np.r_[x[1], x[2], x[3], x[4]] for x in rec["sets"] if x[0] == 0], 0)
            print(q, f"miss {f[0]:.2f} MR {f[1]:.0e} S {S:.2f} largest {max(size.values()):.2f} up", " ".join(f"{z:.0e}" for z in m[:3]), "down", " ".join(f"{z:.0e}" for z in m[3:6]), "Vtb", m[9].round(2), "nu", " ".join(f"{z:.0e}" for z in np.median([x[-1] for x in rec["sets"]], 0)), round(time() - t0), flush=True)
        else:
            print(q, "a pair under 1 TeV")


LOOP = -.0619 * .37 * (7.4 / 5)**2                                          # one-loop mass^2 of 1 and 27 at the empty point (build-loop20), in units of M^2


def higgs(t, many="24"):
    """the four (1,2,2) without charge, 1, 27, 95, 684: tree-level masses with the sizes of each zero; the lightest one; the one-loop term that joins H_u and the conjugate of H_d"""
    H, t = [1, 27, 95, 684], float(t)
    Z = pickle.load(open("local/nine/n30_zeros.pkl", "rb"))[:int(many)]
    lows = [int(next(i for i in np.flatnonzero((p.br == p.br[h]).all(1)) if np.abs(p.b[i] - p.b[h] + LW + AR).max() < 1e-6)) for h in H]
    one = np.r_[np.zeros(6, int), 6, 6, 6]
    for q, z in enumerate(Z):
        size, S = sized(z, t)
        Values.size = size
        R = Values(ON, BR)
        i, j = np.repeat(H, 4), np.tile(lows, 4)
        a, r = p.b[i] + p.b[j], p.br[i] + p.br[j]
        # bosons: sum of the right labels = one + n - 1 changes; the tables hold minus the fields
        e = R.most(R.T, R.eT, -U.HL(-a), r - one, R.B[0][0], lambda n, y: U.pictures(y, n - 1) if n else np.zeros(len(y), bool))
        W = np.where(e < OFF, np.exp(-np.minimum(e, 90)), 0).reshape(4, 4)
        num = R.number(a, r).reshape(4, 4)
        b = R.loop(U.HL(a), r, R.G[0][0], 0).reshape(4, 4)
        n_ = np.hypot(size[12], size[38]); L = np.array([size[12], -size[38], 0, 0]) / n_
        low_, share = [], []
        for seed in range(20):
            c = np.random.default_rng(seed); k = np.triu(c.uniform(.5, 1.5, (4, 4)) * c.choice([-1, 1], (4, 4))); k = k + np.triu(k, 1).T; k[:2, 2] = k[2, :2] = 1
            m = W * k; w, v = np.linalg.eigh(m @ m.T); low_.append(w[0]); share.append((v[:, 0] @ L)**2)
        B = U.ELL * max(np.exp(-b[x, y]) * abs(L[x] * L[y]) for x in range(2) for y in range(2) if num[x, y] == 0) if (num[:2, :2] == 0).any() else 0.
        if q == 0:
            print("tree-level masses / M, rows and columns", H); print(W.round(4)); print("breakers that H_i H_j needs (0: allowed by charge)"); print(num); print("one-loop M^2 mass: -%.3f" % -LOOP)
        print(q, f"12/38 {size[12] / size[38]:.2f} | lightest tree mass^2 / M^2, median {np.median(low_):.1e} ({min(low_):.0e} to {max(low_):.0e}) share of H_L {np.median(share):.2f} | 95: {size[12]**2 + size[38]**2:.1e} | B / M^2 {B:.1e}", flush=True)


def show(t, eps="0,1"):
    """medians over the zeros (each zero: median of its sets), all counted"""
    d = pickle.load(open(f"local/nine/n30_{float(t)}.pkl", "rb"))
    ok = [r for r in d.values() if "sets" in r]
    print("zeros", len(d), "| miss", np.round(sorted(r["miss"] for r in d.values()), 2).tolist(), "| under 0.5:", sum(r["miss"] < .5 for r in d.values()))
    qs = lambda x: f"{np.median(x):.1e} ({np.quantile(x, .1):.0e} to {np.quantile(x, .9):.0e})"
    print("M_R", qs([r["MR"] for r in ok]), "| S", qs([r["S"] for r in ok]), "| lightest new quark", qs([float(r["new"][0]) for r in ok]), "| charm product", qs([r["size"][52] * r["size"][649] * r["size"][673] * r["size"][679] for r in ok]))
    for e in map(float, eps.split(",")):
        m = np.array([np.median([np.r_[x[1], x[2] / x[1][0], x[3] / x[1][0], x[4:9], x[9]] for x in r["sets"] if x[0] == e], 0) for r in ok])
        m[:, 1:3] /= m[:, :1]
        for q, nm in enumerate("top|charm/top|up/top|bottom/top|strange/top|down/top|tau/top|mu/top|e/top|V_tb|V_cs|V_cb|V_us|nu3|nu2|nu1".split("|")):
            print(f"  conj/field {e}: {nm:12s}", qs(m[:, q]))
        if e == 0:
            x = np.array([np.log([r["size"][i] for i in ON]) for r in ok])
            for q, nm in ((1, "charm"), (3, "bottom"), (13, "nu3"), (14, "nu2")):
                c = [np.corrcoef(x[:, k], np.log(m[:, q] + 1e-30))[0, 1] for k in range(len(ON))]
                print("    goes with", nm, [(ON[k], round(c[k], 2)) for k in np.argsort(-np.abs(c))[:5]])
            a = np.array([r["miss"] < .5 for r in ok]); b = (m[:, 1] > 1e-3) & (m[:, 1] < 1e-2); c = (m[:, 13] > .01) & (m[:, 13] < .25) & (m[:, 14] > 9e-4) & (m[:, 14] < .09)
            print("  zeros with forces", a.sum(), "charm in 0.001 to 0.01", b.sum(), "neutrinos", c.sum(), "forces and neutrinos", (a & c).sum(), "all three", (a & b & c).sum(), "bottom over 0.005", (m[:, 3] > .005).sum())


if __name__ == "__main__":
    print("see build_n30.py orders") if len(sys.argv) < 2 else globals()[sys.argv[1]](*sys.argv[2:])
