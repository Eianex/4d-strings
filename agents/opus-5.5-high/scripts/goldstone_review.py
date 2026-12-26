# ruff: noqa: E501
"""Goldstone directions in the mass matrices of the stored vacua (task goldstone-review). The statement is in goldstone.py.

toy                                   SU(2) broken by two complex triplets, F = D = 0 in 40 digits: M g = 0, the spectrum with gauginos, and the wrong complement
programs                              every function that takes a Goldstone direction out, against a matrix with a known answer
m1 X.pkl CERT.json.gz NAME OUT.json [DRAWS] [LAWS]    551D40AD725A: |M g|, N without mass and light neutrinos in multiprecision, the same draws three ways:
                                      published (conjugate, generators without the phases), complement (only the conjugate corrected), drawn (phases too: the true g),
                                      invariant (true g, and the N N coefficients of the draw made invariant under the odd hidden roots)
m4 T.pkl CERT.json.gz NAME [DRAWS]    C14C91A0588D: |M g| and N pairs without mass, drawn and invariant
m3 X.pkl CERT.json.gz NAME [DRAWS]    B565D9970A05 class 18: the e block with its eaten pair, drawn and invariant
Invariance: for a root E that is odd under the matter parity, W = W0(phi) + N^T M(phi) N / 2 + ... is invariant to first order in N iff M(phi) (E phi) + E^T grad W0(phi) = 0 as a
polynomial. The programs drew M without it; `Tie` moves the drawn coefficients the least distance that makes it hold (integer equations, residual in 113 bits).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE COMMAND ...
"""

import json
import os
import pickle
import sys

import goldstone as gs
import mpmath as mp
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import lsqr

L = np.longdouble


def links(d):
    """[{from: [(to, z)]}] of the stored generators of the hidden roots on all the fields (phases of the exact couplings), each root and its negative."""
    import a2cubed_51_check_rules as ru

    out = []
    for _, r in json.loads((ru.DATA / gs.QUARTIC[d["key"]]).read_text())["generators"]:
        for flip in (0, 1):
            g = {}
            for j, i, x, _y in r:
                assert abs(_y) < 1e-9
                z = np.sign(x) * np.sqrt(L(round(2 * x * x)) / 2)          # moduli 1 and 1/sqrt(2)
                assert abs(abs(z) - abs(x)) < 1e-6
                a, b = (int(i), int(j)) if flip else (int(j), int(i))
                g.setdefault(b, []).append((a, z))
            out.append(g)
    return out


class Tie:
    """The coefficients of some tensors made invariant under the hidden roots. legs: {tensor: [ids of each leg]}; close(ids) says which monomials of the variation are
    closed, that is, get contributions from tabulated terms only. known: terms (coefficient, ids) with fixed numbers. phi_i -> E_ij phi_j in every factor, coefficient by coefficient."""

    def __init__(self, d, k, gens, legs, close, known=()):
        n, ids, eq, a, rhs, self.t = d["n"], [int(i) for i in d["ids"]], {}, [], [], []
        back = []                                                        # {i: [(j, z)]}: phi_i -> sum_j E_ij phi_j
        for g in gens:
            b = {}
            for j, to in g.items():
                for i, z in to:
                    b.setdefault(i, []).append((j, z))
            back.append(b)

        def vary(mono, put):
            for r, b in enumerate(back):
                for q, i in enumerate(mono):
                    for j, z in b.get(i, ()):
                        out = tuple(sorted([*mono[:q], j, *mono[q + 1:]]))
                        if close(out):
                            put(eq.setdefault((r, out), len(eq)), z)

        for name, lg in legs.items():
            for t in np.flatnonzero(d["ten"] == d["names"].index(name)):
                q = [ids[a_] for a_ in d["pos"][t] if a_ < n]
                if len(q) + len(lg) > k:
                    continue
                e = np.unravel_index(d["ent"][t], d["shape"][name])
                u = len(self.t)
                self.t.append(int(t))
                vary([*(lg[a_][i] for a_, i in enumerate(e)), *q], lambda s, z, u=u: a.append((s, u, z)))
        for c, q in known:
            vary(list(q), lambda s, z, c=c: rhs.append((s, -c * z)))
        self.t = np.array(self.t)
        self.r, self.c, self.z = np.array([q[0] for q in a]), np.array([q[1] for q in a]), np.array([q[2] for q in a], L)
        self.rhs = np.zeros(len(eq), np.clongdouble)
        for s, z in rhs:
            self.rhs[s] += z
        self.big = csr_matrix((self.z.astype(float), (self.r, self.c)), shape=(len(eq), len(self.t)))

    def miss(self, c):
        r = -self.rhs.copy()
        np.add.at(r, self.r, self.z * c[self.c])
        return r

    def __call__(self, c):
        """All coefficients of the draw, those of the tensors moved the least distance: (113-bit numbers, largest miss before, after, relative move)."""
        c = np.asarray(c).astype(np.clongdouble)
        z = c[self.t].copy()
        z0, r0 = z.copy(), float(np.abs(self.miss(z)).max())
        for _ in range(12):
            r = self.miss(z)
            s = np.abs(r).max()
            if s < 1e-29:
                break
            g = (r / s).astype(complex)
            z = z - s * (lsqr(self.big, g.real, atol=1e-13, btol=1e-13, iter_lim=20000)[0] + 1j * lsqr(self.big, g.imag, atol=1e-13, btol=1e-13, iter_lim=20000)[0])
        c[self.t] = z
        return c, r0, float(np.abs(self.miss(z)).max()), float(np.linalg.norm((z - z0).astype(complex)) / np.linalg.norm(z0.astype(complex)))


def ties(d, m, k):
    """The two closed systems of a matter-parity table: N N with W0, and H L with L H_u N."""
    import a2cubed_51_check_rules as ru
    import a2cubed_alist_ceiling as ce

    c, x, ph = ce.pr.Vac(d["key"]).ru, d["parity"], d["phase"]
    ids = [int(i) for i in d["ids"]]
    odd = [c.neutral[q] for q in c.by["1"] if x[q]]
    h, el = ru.legs(c, "H L")
    assert (len(h), len(el)) == tuple(d["shape"]["ML"]) and len(odd) == d["shape"]["MN"][0]
    lep, hu = [i for q, i in el if x[q] == ph["L"]], [i for q, i in h if x[q] == ph["Hu"]]
    ro, co, so_, si, sl, su = ({i for _, i in h}, {i for _, i in el}, set(odd), set(ids), set(lep), set(hu))
    w = [(np.clongdouble(z), [ids[i] for i in np.repeat(np.arange(d["n"]), e)]) for e, z in zip(np.asarray(m.x), m.c, strict=True) if e.sum() <= k]

    def nn(out):
        q = sum(i in so_ for i in out)
        return all(i in so_ or i in si for i in out) and 1 <= q <= 2      # one N: odd roots, from W0 and N N; two N: even roots, from N N

    def hl(out):
        a, b, q = [i for i in out if i in ro], [i for i in out if i in co], [i for i in out if i in so_]
        rest = sum(i in si for i in out)
        if len(a) != 1 or len(b) != 1 or rest + len(q) + 2 != len(out):
            return False
        lepton, up = b[0] in sl, a[0] in su
        return lepton and up and len(q) <= 1 or not q and lepton != up    # not q: with lepton == up an odd root, needs only H L and L H_u N if (lepton, up)

    gens = links(d)
    return (Tie(d, k, gens, {"MN": [odd, odd]}, nn, w), Tie(d, k, gens, {"ML": [[i for _, i in h], [i for _, i in el]], "yn": [lep, hu, odd]}, hl))


# ---------------------------------------------------------------- known answers

def toy():
    """W = s1 (A.A - u1) + s2 (B.B - u2) + s3 (A.B - u3), A and B triplets of SU(2) (generators (T_a)_bc = -i eps_abc), u complex. F = 0 at s = 0; D = 0 by the complexified orbit."""
    mp.mp.dps = 40
    rng = np.random.default_rng(3)
    eps = np.zeros((3, 3, 3))
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        eps[i, j, k], eps[i, k, j] = 1, -1
    t = [-1j * e for e in eps]
    a, b = (rng.normal(size=3) + 1j * rng.normal(size=3) for _ in range(2))
    v = [[mp.mpc(z) for z in a], [mp.mpc(z) for z in b]]
    mul = lambda x, y: [mp.fsum(mp.mpc(x[i, j]) * y[j] for j in range(3)) for i in range(3)]  # noqa: E731
    for _ in range(4000):                                                # steps exp(-e D.T) along the complexified orbit until D = v^+ T v = 0
        dd = [mp.re(mp.fsum(mp.conj(x[i]) * y[i] for x in v for y in [mul(q, x)] for i in range(3))) for q in t]
        if max(abs(z) for z in dd) < mp.mpf("1e-34"):
            break
        gen = mp.matrix(3, 3)
        for q, z in zip(t, dd, strict=True):
            gen -= z / (2 * mp.fsum(abs(w) ** 2 for x in v for w in x)) * mp.matrix(q.tolist())
        e = mp.expm(gen)
        v = [[mp.fsum(e[i, j] * x[j] for j in range(3)) for i in range(3)] for x in v]
    a, b = v
    m = mp.zeros(9)                                                      # fields A (0-2), B (3-5), s (6-8); s = 0, so only the entries s A, s B are on
    for i in range(3):
        for r, (x, y) in enumerate(((2 * a[i], 0), (0, 2 * b[i]), (b[i], a[i]))):
            m[6 + r, i] = m[i, 6 + r] = x
            m[6 + r, 3 + i] = m[3 + i, 6 + r] = y
    ladder = [t[0] + 1j * t[1], t[0] - 1j * t[1], t[2]]
    g = [mp.matrix([*mul(q, a), *mul(q, b), 0, 0, 0]) for q in ladder]
    nm = lambda x: mp.sqrt(mp.fsum(abs(z) ** 2 for z in x))  # noqa: E731
    out = {"largest |D|": mp.nstr(max(abs(z) for z in dd), 3), "|M g| / |M| |g|": [mp.nstr(nm(m * x) / nm(m) / nm(x), 3) for x in g], "|M conj(g)| / |M| |g|": [mp.nstr(nm(m * x.conjugate()) / nm(m) / nm(x), 3) for x in g]}
    full = mp.zeros(12)                                                  # with the three gauginos, orthonormal generators
    full[:9, :9] = m
    for k, q in enumerate(t):
        x = [*mul(q, a), *mul(q, b), 0, 0, 0]
        for i in range(9):
            full[9 + k, i] = full[i, 9 + k] = mp.sqrt(2) * mp.conj(x[i])
    s = sorted(mp.svd_c(full, compute_uv=False))
    gm = np.array([[complex(z) for z in x] for x in g])
    mc = np.array([[complex(m[i, j]) for j in range(9)] for i in range(9)])
    vec = np.array([[complex(z) for z in [*mul(q, a), *mul(q, b)]] for q in t])
    heavy = np.sqrt(2) * np.linalg.svd(vec, compute_uv=False)
    for name in ("right", "old"):
        os.environ["GOLDSTONE"] = name
        p = gs.rest(gm, 9)
        cut = np.linalg.svd(p.T @ mc @ p, compute_uv=False)
        both = np.sort(np.r_[cut, heavy, heavy])
        out[f"{name} complement: cut M and vectors against the whole matrix, largest difference"] = float(np.abs(both - np.array([float(z) for z in s])).max())
        out[f"{name} complement: masses"] = np.round(np.sort(cut), 6).tolist()
    os.environ["GOLDSTONE"] = ""
    print(json.dumps(out, indent=1))
    return out


def programs():
    """A random complex M with M g = 0 (rows and columns), two directions g: what each function leaves, against the singular values of M that are not zero."""
    import a2cubed_alist_walk as aw
    import real_551d_mp as rm

    rng, out = np.random.default_rng(1), {}
    z = lambda *s: rng.normal(size=s) + 1j * rng.normal(size=s)  # noqa: E731
    n, g = 7, z(2, 7)
    q = np.linalg.qr(g.T)[0]
    pr = np.eye(n) - q @ q.conj().T                                      # hermitian projector on the complement: pr g = 0
    s0 = z(n, n)
    m = pr.T @ (s0 + s0.T) @ pr                                          # symmetric, m g = 0
    want = np.linalg.svd(m, compute_uv=False)[:n - 2]
    err = lambda s: float(np.abs(np.sort(np.asarray(s, float))[::-1][:n - 2] - want).max())  # noqa: E731
    sv = lambda a: np.linalg.svd(a, compute_uv=False)  # noqa: E731
    for name in ("right", "old"):
        os.environ["GOLDSTONE"] = name
        p = gs.rest(g, n)
        c = rm.cplx(rm.complement([[mp.mpc(x) for x in r] for r in g], n)[0])
        out[name] = {"b565_walk and structure_551d (goldstone.rest)": err(sv(p.T @ m @ p)), "real_551d_mp.complement": err(sv(c.T @ m @ c)), "allorders_point, e62f_set_full, hidden_invariants_check (goldstone.clear), rows": err(sv(gs.clear(m, g)))}
    os.environ["GOLDSTONE"] = ""
    p = aw.perp(list(g), n, 2)
    out["not changed"] = {"a2cubed_alist_walk.perp": err(sv(p.T @ m @ p))}
    ln, _, bad = aw.light_n(m, aw.basis(list(g)), aw.basis(list(g)))
    out["not changed"]["a2cubed_alist_walk.light_n: N left without mass (0)"] = [int(ln.shape[1]), int(bad)]
    m3 = pr.T @ np.diag([0, 0, 0, 1, 1, 1, 1.0]) @ z(n, n) @ pr           # rank 4: three zero directions, two of them g (from 7 - 4)
    ln = aw.light_n(m3, aw.basis(list(g)), aw.basis(list(g)))[0]
    out["not changed"]["the same, one more massless N: count, |M x|, |g^+ x|"] = [int(ln.shape[1]), float(np.abs(m3 @ ln).max()), float(np.abs(g.conj() @ ln).max())]
    print(json.dumps(out, indent=1))
    return out


# ---------------------------------------------------------------- the stored points

def tensors(d, y, c, names, live=None):
    """Tensors NAMES in mpmath with 113-bit coefficients c and vevs y."""
    import real_551d_mp as rm

    n, out = d["n"], {}
    cache = {} if live is None else live
    for name in names:
        o = [mp.mpc(0)] * int(np.prod(d["shape"][name]))
        for t in np.flatnonzero((d["ten"] == d["names"].index(name)) & (c != 0)):
            key = tuple(sorted(int(a) for a in d["pos"][t] if a < n))
            if key not in cache:
                z = mp.mpc(1)
                for a in key:
                    z *= y[a]
                cache[key] = z
            if cache[key] != 0:
                o[int(d["ent"][t])] += rm.mpc(c[t]) * cache[key]
        out[name] = np.array(o, dtype=object).reshape(d["shape"][name])
    return out


def act(b, y):
    return [mp.fsum(int(b[i, j]) * y[j] for j in np.flatnonzero(b[i])) for i in range(len(b))]


def norm(x):
    return mp.sqrt(mp.fsum(abs(z) ** 2 for z in np.asarray(x, dtype=object).ravel()))


def m1(path, cert, name, out, draws=6, laws="AB"):
    import a2cubed_alist_walk as aw
    import b565_degree9_solve as so
    import climb_551d as cl
    import climb_551d_nu as cn
    import real_551d as rl
    import real_551d_mp as rm

    mp.mp.dps = 50
    rm.ZERO = mp.mpf("1e-25")
    rec, _, y, _ = rm.stored(cert, name)
    k = rec["degree"]
    d, m, p = rl.build(path, rec["variant"], rec["wdraw"], k, show=False)
    m.c = rl.tz.sharp(m)
    b = d["vec N"]
    tn, tl = ties(d, m, k)
    print("terms and equations: N N", tn.big.shape[::-1], "H L with L H_u N", tl.big.shape[::-1], flush=True)
    with open(path, "rb") as h:
        plain = pickle.load(h)["vec N"]                                  # entries without the phases of the vertex operators
    gold, bare = ([x for x in (act(a, y) for a in q) if norm(x) > mp.mpf("1e-30")] for q in (b, plain))
    ph, res = d["phase"], {"point": rec["name"], "degree": k, "Goldstone vectors on the odd N": len(gold), "draws": {}}
    big = np.array([[complex(z) for z in g] for g in gold])
    res["|sum g_i g_i| / |g|^2 (1 = conj(g) is the same direction)"] = np.round(np.abs((big**2).sum(1)) / (np.abs(big) ** 2).sum(1), 3).tolist()
    s_ = np.linalg.svd(np.vstack([big, big.conj()]), compute_uv=False)
    res["rank of g, and of g with conj(g)"] = [int(np.linalg.matrix_rank(big, 1e-9)), int((s_ > 1e-9 * s_[0]).sum())]
    live = {}
    for law in laws:
        cl.law(law)
        for seed in range(100, 100 + int(draws)):
            p.draw(np.random.default_rng(seed))
            so.cut(p, d, k)
            c0 = p.c.astype(np.clongdouble)
            c1, *miss = tn(c0)
            c1, *miss2 = tl(c1)

            def light(c):
                ml = tensors(d, y, c, ["ML", "yn"], live)
                u = rm.svd(ml["ML"][np.ix_(p.oh, p.ol)])[0]
                hu = rm.conj(u[:, min(len(p.oh), len(p.ol)) - 1])
                ll = rm.null(ml["ML"][np.ix_(p.r["L"] != ph["Hu"], p.co["L"] == ph["L"])], 3)
                return np.einsum("abc,ai,b->ic", ml["yn"], ll, hu)

            y0, y1 = light(c0), light(c1)
            lo = lambda t: np.array([(d["pos"][q] < d["n"]).sum() + (3 if d["names"][d["ten"][q]] == "yn" else 2) <= 4 for q in t.t])  # noqa: E731, B023
            row = {"exact terms (degree 3 and 4) moved by the invariance": [float(np.abs((c1 - c0)[t.t][lo(t)]).max()) for t in (tn, tl)], "invariance of N N, of H L: largest miss as drawn, after, relative move": [miss, miss2]}
            for kind, c, env, gg in (("published", c0, "old", bare), ("complement", c0, "", bare), ("drawn", c0, "", gold), ("invariant", c1, "", gold)):
                a, yn = tensors(d, y, c, ["MN"], live)["MN"], y1 if kind == "invariant" else y0
                nn = a + a.T
                os.environ["GOLDSTONE"] = env
                pr, eaten = rm.complement(gg, len(nn))
                os.environ["GOLDSTONE"] = ""
                q = rm.neutral(mp.matrix((pr.T @ nn @ pr).tolist()), mp.matrix((yn @ pr).tolist()) * mp.mpf(aw.VH) / mp.mpf(aw.MS))
                row[kind] = {"|M g| / |M| |g|": [float(norm(nn @ np.array(g, dtype=object)) / norm(nn) / norm(g)) for g in gg], "|L H_u N along g| / |g|": [float(norm(yn @ np.array(g, dtype=object)) / norm(g)) for g in gg], "eaten": eaten, "N without mass": q["N without mass"], "least pivots": q["least pivots over the largest"],
                             "lightest massive N GeV": q["lightest N with mass, GeV (pivot)"], "light eV": q["light states eV"], "seesaw eV": q["seesaw alone eV"], "Dirac eV": q["Dirac with the massless N, eV"], "13": cn.passes(q)}
            res["draws"][f"{law} {seed}"] = row
            print(law, seed, "miss", [f"{z:.1e}" for z in (*miss, *miss2)], {a: (row[a]["N without mass"], f"Dirac {max(row[a]['Dirac eV'], default=0):.3g} eV", f"seesaw {row[a]['seesaw eV'][2]:.3g} eV", f"least N {row[a]['lightest massive N GeV']:.2g} GeV", f"Mg {max(row[a]['|M g| / |M| |g|']):.0e}", row[a]["13"]) for a in ("published", "complement", "drawn", "invariant")}, flush=True)
            json.dump(res, open(out, "w"), indent=0, default=float)
    cl.law("A")


if __name__ == "__main__":
    {f.__name__: f for f in (toy, programs, m1)}[sys.argv[1]](*sys.argv[2:])
