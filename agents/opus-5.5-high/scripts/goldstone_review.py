# ruff: noqa: E501
"""Goldstone directions in the mass matrices of the stored vacua (task goldstone-review). The statement is in goldstone.py.

toy                                   SU(2) broken by two complex triplets, F = D = 0 in 40 digits: M g = 0, the spectrum with gauginos, and the wrong complement
programs                              every function that takes a Goldstone direction out, against a matrix with a known answer
m1 X.pkl CERT.json.gz NAME OUT.json [DRAWS] [LAWS] [VEVS.json]    551D40AD725A: |M g|, N without mass and light neutrinos in multiprecision, the same draws three ways:
                                      published (conjugate, generators without the phases), complement (only the conjugate corrected), drawn (phases too: the true g),
                                      invariant (true g, and the N N coefficients of the draw made invariant under the odd hidden roots)
blocks X.pkl CERT NAME [LAW SEED]                     the N N matrix block by block, as drawn and made invariant
filling CERT DIR LAW DRAW OUT.json.gz                 a filling of s551d_checks.count (DIR: its folder of terms), to be given to m1 as LAWS
forced CODE T.pkl BEFORE.pkl                          the drawn terms that invariance puts to zero, explained one by one
table OUT.json M1.json ...                          the outputs of m1 in short form
pairs T.pkl CERT.json.gz NAME OUT.json [DRAWS]        C14C91A0588D and B565D9970A05 class 18: the e and N Nbar blocks with their eaten pairs, the same way
Invariance: for a root E that is odd under the matter parity, W = W0(phi) + N^T M(phi) N / 2 + ... is invariant to first order in N iff M(phi) (E phi) + E^T grad W0(phi) = 0 as a
polynomial. The programs drew M without it; `Tie` moves the drawn coefficients the least distance that makes it hold (integer equations, residual in 113 bits).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE COMMAND ...
"""

import gzip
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


def phases(d):
    import a2cubed_alist_ceiling as ce
    import a2cubed_filters_all as al

    v, n = ce.pr.Vac(d["key"]), 3 if d["net N"] == 3 else 2
    val = al.even(v.c, np.array(d["chi"]), n)[0]
    return v.ru, {q: int(val[i]) for q, i in v.c.top.items()}, n


def ties(d, m, k, what=("MN", "HL")):
    """The closed systems of a table: MN (N N with W0), HL (H L with L H_u N), Me (eb e with W0). A monomial of the variation is closed if only tabulated terms reach it."""
    import a2cubed_51_check_rules as ru

    c, x, n = phases(d)
    ph, ids = d["phase"], [int(i) for i in d["ids"]]
    of = {}
    for t in c.by:
        for q in c.by[t]:
            if t == "1":
                of[c.neutral[q]] = x[q] % n
    p = -(ph["L"] + ph["Hu"]) % n
    nu, nb = ([c.neutral[q] for q in c.by["1"] if x[q] % n == s] for s in (p, -p % n))
    h, el = ru.legs(c, "H L")
    eb, e = ru.legs(c, "eb e")
    of |= {i: x[q] % n for lg in (h, el, eb, e) for q, i in lg}
    assert (len(h), len(el)) == tuple(d["shape"]["ML"]) and (len(nb), len(nu)) == tuple(d["shape"]["MN"]) and (len(eb), len(e)) == tuple(d["shape"]["Me"])
    lep, hu = [i for q, i in el if x[q] % n == ph["L"] % n], [i for q, i in h if x[q] % n == ph["Hu"] % n]
    allids = lambda lg: [i for _, i in lg]  # noqa: E731
    ro, co, si, sn, sb, sl, su, se, seb = (set(q) for q in (allids(h), allids(el), ids, nu, nb, lep, hu, allids(e), allids(eb)))
    w = [(np.clongdouble(z), [ids[i] for i in np.repeat(np.arange(d["n"]), r)]) for r, z in zip(np.asarray(m.x), m.c, strict=True) if r.sum() <= k]

    def split(out, *sets):
        """Fields of OUT in each set, or None if one is neither there nor a vev."""
        q = [i for i in out if i not in si]
        return [[i for i in q if i in s] for s in sets] if all(any(i in s for s in sets) for i in q) else None

    zero = lambda out: sum(of[i] for i in out) % n == 0  # noqa: E731

    def nn(out):
        q = [i for i in out if i not in si]
        if not all(i in sn or i in sb for i in q) or not q:
            return False
        return len(q) == 1 or len(q) == 2 and zero(out) and (n == 2 or (q[0] in sn) != (q[1] in sn))

    def ee(out):
        q = split(out, se, seb)
        return bool(q) and (len(q[0]) + len(q[1]) == 1 or len(q[0]) == len(q[1]) == 1 and zero(out))

    def hl(out):
        q = split(out, ro, co, sn)
        if not q or len(q[0]) != 1 or len(q[1]) != 1:
            return False
        light = q[0][0] in su and q[1][0] in sl
        return len(q[2]) == 0 and (light or zero(out)) or len(q[2]) == 1 and light and zero(out)

    gens = links(d)
    one = {"MN": lambda: Tie(d, k, gens, {"MN": [nb, nu]}, nn, w), "HL": lambda: Tie(d, k, gens, {"ML": [allids(h), allids(el)], "yn": [lep, hu, nu]}, hl), "Me": lambda: Tie(d, k, gens, {"Me": [allids(eb), allids(e)]}, ee, w)}
    return [one[q]() for q in what]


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


def m1(path, cert, name, out, draws=6, laws="AB", vevs=None):
    import a2cubed_alist_walk as aw
    import b565_degree9_solve as so
    import climb_551d as cl
    import climb_551d_nu as cn
    import real_551d as rl
    import real_551d_mp as rm

    mp.mp.dps = 50
    rm.ZERO = mp.mpf(os.environ.get("ZERO", "1e-25"))
    rec, sy, y, _ = rm.stored(cert, name)
    if vevs:                                                             # a point of another program at the same W: json with 'v (re, im)' in the order of the fields of CERT
        q = json.load(open(vevs))
        q = q[0] if isinstance(q, list) else q
        y, rec["name"] = [rm.read(z) for z in q["v (re, im)"]], os.path.basename(vevs)
    V, rf, rd = sy.measure(y)[:3]
    print(rec["name"], "V", mp.nstr(V, 3), "relative F", mp.nstr(rf, 3), "D", mp.nstr(rd, 3), flush=True)
    assert V < mp.mpf("1e-50") or V < mp.mpf("1e-30") and rf < 1e-30             # the xi of the file is rounded at 1e-17
    k = int(os.environ.get("CUT", rec["degree"]))                        # below the degree of the point only if its F vanishes term by term: the N N terms of the table stop at seven vevs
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
    for law in laws.split(",") if "." in laws else laws:                 # A, B: draws of this session's codes; or a file of filling()
        if law in "AB":
            cl.law(law)
        for seed in range(100, 100 + int(draws)) if law in "AB" else [0]:
            if law in "AB":
                p.draw(np.random.default_rng(seed))
                so.cut(p, d, k)
                c0 = p.c.astype(np.clongdouble)
            else:
                c0, _ = other(d, law)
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


def blocks(path, cert, name, law="A", seed=100):
    """Connected blocks of the N N matrix at a point (states linked by an entry that is on): size, eaten directions, rank as drawn and made invariant, coupling to the light L."""
    import b565_degree9_solve as so
    import climb_551d as cl
    import real_551d as rl
    import real_551d_mp as rm

    mp.mp.dps = 50
    rec, _, y, _ = rm.stored(cert, name)
    k = rec["degree"]
    d, m, p = rl.build(path, rec["variant"], rec["wdraw"], k, show=False)
    m.c = rl.tz.sharp(m)
    tn, tl = ties(d, m, k)
    gold = [x for x in (act(a, y) for a in d["vec N"]) if norm(x) > mp.mpf("1e-30")]
    cl.law(law)
    p.draw(np.random.default_rng(int(seed)))
    so.cut(p, d, k)
    c0 = p.c.astype(np.clongdouble)
    c1 = tl(tn(c0)[0])[0]
    got = {}
    for kind, c in (("drawn", c0), ("invariant", c1)):
        a = tensors(d, y, c, ["MN"], {})["MN"]
        got[kind] = a + a.T
    n = len(got["drawn"])
    on = np.array([[abs(z) > 1e-25 for z in r] for r in got["drawn"]])
    for g in gold:
        s = [i for i in range(n) if abs(g[i]) > 1e-25]
        on[np.ix_(s, s)] = True
    lab, q = -np.ones(n, int), 0
    for i in range(n):
        if lab[i] < 0:
            todo = [i]
            while todo:
                j = todo.pop()
                if lab[j] < 0:
                    lab[j] = q
                    todo += np.flatnonzero(on[j]).tolist()
            q += 1
    print("states", n, "eaten", len(gold))
    for b in range(q):
        s = np.flatnonzero(lab == b)
        gs_ = [[g[i] for i in s] for g in gold]
        gs_ = [g for g in gs_ if norm(g) > mp.mpf("1e-30")]
        pr, e = rm.complement(gs_, len(s))
        line = {}
        for kind, a in got.items():
            sv = rm.svd(pr.T @ a[np.ix_(s, s)] @ pr)[1]
            line[kind] = [int(sum(z > mp.mpf("1e-25") for z in sv)), *(mp.nstr(z, 2) for z in sorted(sv))]
        print("block", b, "labels", s.tolist(), "eaten", e, "kept", pr.shape[1], "\n  rank and values, drawn", line["drawn"], "\n  invariant", line["invariant"], flush=True)


def filling(cert, out, law, draw, dest):
    """The filling (LAW, DRAW) of s551d_checks.count for the terms of N N, H L and L H_u N, keyed by component states; OUT: its folder of terms. Its own process: that program stops above 190 MB."""
    import s551d_second as s

    _, _, f62, legs, rows, shape, _, _, keep, _, deg, exact = s.load_tensors(cert, out)
    with gzip.open(os.path.join(out, "check_terms.json.gz"), "rt", encoding="utf8") as h:
        tt = json.load(h)
    r2, l2 = tt["rows"], tt["legs"]
    rng, tab = np.random.default_rng(7740 + int(draw)), s.exact_table()
    u1, p1 = rng.uniform(0, 1, len(rows)), rng.uniform(0, 2 * np.pi, len(rows))
    u2, p2 = rng.uniform(0, 1, len(r2)), rng.uniform(0, 2 * np.pi, len(r2))
    mod = lambda u: 0.5 + u if law == "A" else 3.0 ** (2 * u - 1)  # noqa: E731
    got = []
    for a, (n, e, _k, _f, row) in enumerate(rows):
        if n == "ML" and deg[a] <= 7 and keep[a]:
            z = complex(np.nan_to_num(exact[a]) if deg[a] <= 4 else mod(u1[a]) * np.exp(1j * p1[a]))
            got.append([n, [int(legs[n][b][i][1]) for b, i in enumerate(np.unravel_index(e, shape[n]))], sorted(int(f62[i]) for i in row), z.real, z.imag])
    for a, (n, e, k, _f, kp, row) in enumerate(r2):
        g = (2 if n == "MN" else 3) + k
        if n in ("MN", "yn") and g <= 7 and kp:
            at = [int(l2[n][b][i][1]) for b, i in enumerate(np.unravel_index(e, [len(q) for q in l2[n]]))]
            v = sorted(int(f62[i]) for i in row)
            z = complex(np.nan_to_num(tab.get(tuple(sorted((*at, *v))), 0.0)) if g <= 4 else mod(u2[a]) * np.exp(1j * p2[a]))
            got.append([n, at, v, z.real, z.imag])
    with gzip.open(dest, "wt") as h:
        json.dump({"law": law, "draw": int(draw), "N": [int(i) for _, i, _ in l2["MN"][0]], "terms": got}, h)
    print(len(got), "terms", s.bt.PEAK if hasattr(s, "bt") else "")


def other(d, src):
    """A file of filling() put on the terms of the table D: (coefficients, largest difference in the exact terms)."""
    import a2cubed_51_check_rules as ru

    q = json.load(gzip.open(src, "rt"))
    got = {(n, tuple(a), tuple(v)): complex(x, y) for n, a, v, x, y in q["terms"]}
    lg = {"ML": [[i for _, i in z] for z in ru.legs(phases(d)[0], "H L")], "MN": [q["N"]] * 2}
    lg["yn"] = [[lg["ML"][1][i] for i in np.flatnonzero(np.array(d["cols"]["L"]) == d["phase"]["L"])], [lg["ML"][0][i] for i in np.flatnonzero(np.array(d["rows"]["L"]) == d["phase"]["Hu"])], q["N"]]
    ids, co, used, gap = [int(i) for i in d["ids"]], np.zeros(len(d["ten"]), np.clongdouble), set(), 0.0
    for t in np.flatnonzero(np.isin(d["ten"], [d["names"].index(z) for z in lg])):
        n = d["names"][d["ten"][t]]
        at = tuple(lg[n][b][i] for b, i in enumerate(np.unravel_index(d["ent"][t], d["shape"][n])))
        key = (n, at, tuple(sorted(ids[a] for a in d["pos"][t] if a < d["n"])))
        if key in got:
            co[t] = got[key]
            used.add(key)
            if len(at) + len(key[2]) <= 4 and d["value"][t] == d["value"][t]:
                gap = max(gap, float(abs(co[t] - d["value"][t])))
    print("filling of the other program: terms", len(got), "placed", len(used), "| exact terms, largest difference", gap, flush=True)
    return co, gap


def frame(vecs, n):
    """(orthonormal directions of the span, orthonormal basis of its hermitian complement as columns) in mpmath."""
    import real_551d_mp as rm

    g = [q for q in vecs if norm(q) > mp.mpf("1e-30")]
    pr, r = rm.complement(g, n)
    return pr, r


def pairs(path, cert, name, out, draws=4):
    """The blocks from which a pair with the charges of e, or N Nbar, is eaten (C14C91A0588D, B565D9970A05 class 18): published = directions without the phases, drawn = with them,
    invariant = also the coefficients of the draw made invariant. Singular values in multiprecision at consistent order."""
    import a2cubed_alist_walk as aw
    import b565_degree9_solve as so
    import b565_top_rule_true as tz
    import real_551d_mp as rm

    mp.mp.dps = 50
    rm.ZERO = mp.mpf(os.environ.get("ZERO", "1e-25"))
    c = json.load(gzip.open(cert, "rt"))
    name = next(q for q in c["points"] if name in q)
    t = c["table"]
    k = t["degree"]
    if c["model"] == "C14C91A0588D":
        import c14c_chosen as cc

        d, m, p = cc.setup(path, t["seed"], t["high"], k)
    else:
        import b565_redo as br

        br.law("U")
        d, m, p = br.setup(path, t["high"])
    keys = [str(tuple(q)) for q in d["keys"]]
    y = [mp.mpc(0)] * d["n"]
    for f, z in zip(c["fields"], c["points"][name]["v"], strict=True):
        y[keys.index(str(f["name"]))] = rm.read(z)
    m.c = tz.sharp(m)
    f = [mp.mpc(0)] * d["n"]
    for r, z in zip(np.asarray(m.x), m.c, strict=True):
        if r.sum() <= k and z != 0:
            on = np.flatnonzero(r)
            for i in on:
                w = rm.mpc(z) * int(r[i])
                for j in on:
                    w *= y[j] ** int(r[j] - (j == i))
                f[i] += w
    print("|F| of the point with the W of this table", mp.nstr(norm(f), 3), flush=True)
    assert norm(f) < mp.mpf("1e-28")                                     # the right table: for B565D9970A05 the one with the zeros taken out and the computed terms (ZC.pkl)
    z3 = d["net N"] == 3
    with open(path, "rb") as h:
        bare = pickle.load(h)
    res = {"model": c["model"], "point": name, "degree": k, "draws": {}}
    what = ("Me", "MN", "HL")
    tie = ties(d, m, k, what)
    ph, live = d["phase"], {}
    r_, c_ = np.array(d["rows"]["L"]), np.array(d["cols"]["L"])

    def direct(q, side):
        """Directions on (columns, rows) of the block: e and eb, or N and Nbar."""
        if side == "Me":
            return [act(a, y) for a, _ in q["vec"]], [act(b, y) for _, b in q["vec"]]
        return [act(a, y) for a in q["vec N"][0]], [act(b, y) for b in q["vec N"][1]]

    for seed in range(100, 100 + int(draws)):
        p.draw(np.random.default_rng(seed))
        so.cut(p, d, k)
        c0 = p.c.astype(np.clongdouble)
        c1, miss = c0, {}
        for q, u in zip(what, tie, strict=True):
            c1, *miss[q] = u(c1)
        row = {"invariance: largest miss as drawn, after, relative move": miss}
        for kind, co, q in (("published", c0, bare), ("drawn", c0, d), ("invariant", c1, d)):
            ten, r = tensors(d, y, co, ["Me", "MN", "ML", "yn"], live), {}
            for b in ("Me", "MN") if z3 else ("Me",):
                a = ten[b]
                g1, g2 = direct(q, b)
                (p1, n1), (p2, n2) = frame(g1, a.shape[1]), frame(g2, a.shape[0])
                s, v = rm.svd(p2.T @ a @ p1)[1:]
                zero = sum(1 for z in s if z < mp.mpf("1e-25") * s[0])
                r[b] = {"eaten (columns, rows)": [n1, n2], "|M g| / |M| |g|": [float(max((norm(e @ np.array(g, dtype=object)) / norm(a) / norm(g) for e, gg in ((a, g1), (a.T, g2)) for g in gg if norm(g) > mp.mpf("1e-30")), default=0))],
                        "pairs without mass": zero, "masses GeV, least first": [float(z * aw.MS) for z in sorted(s)[:8]]}
                if b == "MN":
                    ln = p1 @ rm.conj(v).T[:, len(s) - zero:]
            if z3:
                a = ten["ML"][np.ix_(r_ == ph["Hu"], c_ == ph["Hd"])]
                n = min(a.shape)
                hu = rm.conj(rm.svd(a)[0][:, n - 1])
                ml = ten["ML"][np.ix_(r_ == -ph["L"] % 3, c_ == ph["L"])]
                ll = rm.null(ml, ml.shape[1] - ml.shape[0]) if len(ml) else np.array([[mp.mpc(i == j) for j in range(ml.shape[1])] for i in range(ml.shape[1])], object)
                yd = np.einsum("abc,ai,b->ic", ten["yn"], ll, hu) @ ln
                r["Dirac eV"] = [float(z) * aw.VH * 1e9 for z in rm.sv(yd)]
                r["light L, light N"] = [int(ll.shape[1]), int(ln.shape[1])]
            else:                                                        # matter parity: the odd N are their own partners and no odd root exists in class 18
                assert not d["vec N"]
                a, ml, sel = ten["MN"] + ten["MN"].T, ten["ML"], np.ix_(p.oh, p.ol)
                hu = rm.conj(rm.svd(ml[sel])[0][:, min(len(p.oh), len(p.ol)) - 1])
                lower = ml[np.ix_(p.r["L"] != ph["Hu"], p.co["L"] == ph["L"])]
                yn = np.einsum("abc,ai,b->ic", ten["yn"], rm.null(lower, 3), hu)
                q = rm.neutral(mp.matrix(a.tolist()), mp.matrix(yn.tolist()) * mp.mpf(aw.VH) / mp.mpf(aw.MS))
                r["neutral"] = {x: q[x] for x in ("N", "N without mass", "least pivots over the largest", "lightest N with mass, GeV (pivot)", "light states eV", "seesaw alone eV", "Dirac with the massless N, eV")}
            row[kind] = r
        res["draws"][str(seed)] = row
        print(seed, {a: [f"{z:.1e}" for z in b] for a, b in miss.items()}, flush=True)
        for a in ("published", "drawn", "invariant"):
            print("  ", a, json.dumps(row[a]), flush=True)
        json.dump(res, open(out, "w"), indent=0, default=float)


def forced(which, path, before):
    """Terms that were drawn and that invariance puts to zero: is that the symmetry itself, or the zeros of W and N N already taken out of the table (BEFORE: the table with them)? The whole
    orbit of the monomial under the hidden roots is built with every component state, in the table or not, and its invariants are counted. At most about 60 terms per tensor."""
    from collections import Counter, defaultdict

    import a2cubed_51_check_rules as ru
    import b565_degree9_solve as so
    import b565_top_rule_true as tz

    if which == "551D40AD725A":
        import real_551d as rl

        k = 7
        d, m, p = rl.build(path, "Z0", "A0", k, show=False)
    elif which == "C14C91A0588D":
        import c14c_chosen as cc

        k = 10
        d, m, p = cc.setup(path, 1, 1001, k)
    else:
        import b565_redo as br

        k = 10
        br.law("U")
        d, m, p = br.setup(path, 2000)
    m.c = tz.sharp(m)
    p.draw(np.random.default_rng(100))
    so.cut(p, d, k)
    c0 = p.c.astype(np.clongdouble)
    fwd, back = links(d), []
    for g in fwd:
        b = defaultdict(list)
        for i, to in g.items():
            for j, _ in to:
                b[j].append(i)
        back.append(b)
    c, x, n = phases(d)
    ph, ids = d["phase"], [int(i) for i in d["ids"]]
    q = -(ph["L"] + ph["Hu"]) % n
    nu, nb = ([c.neutral[a] for a in c.by["1"] if x[a] % n == s] for s in (q, -q % n))
    h, el = ru.legs(c, "H L")
    leg = {"MN": [nb, nu], "ML": [[i for _, i in h], [i for _, i in el]], "yn": [[i for a, i in el if x[a] % n == ph["L"] % n], [i for a, i in h if x[a] % n == ph["Hu"] % n], nu]}

    def mono(z, t):
        name = z["names"][z["ten"][t]]
        e = np.unravel_index(z["ent"][t], z["shape"][name]) if name != "W" else ()
        return tuple(sorted([*(leg[name][a][i] for a, i in enumerate(e)), *(int(z["ids"][a]) for a in z["pos"][t] if a < z["n"])]))

    every = lambda z: {mono(z, t) for t in np.flatnonzero(np.isin(z["ten"], [z["names"].index(a) for a in (*leg, "W")]))}  # noqa: E731
    with open(before, "rb") as f:
        old = every(pickle.load(f))
    now = {a for a in every(d) if not all(i in ids for i in a)} | {tuple(sorted(ids[i] for i in np.repeat(np.arange(d["n"]), r))) for r, z in zip(np.asarray(m.x), m.c, strict=True) if z != 0}
    for nm, tie in zip(("MN", "HL"), ties(d, m, k), strict=True):
        c1, stat = tie(c0)[0], Counter()
        bad = [t for t in tie.t if abs(c1[t]) < 1e-20 and abs(c0[t]) > 0]
        for t in bad[:: max(1, len(bad) // 60)]:
            m0 = mono(d, t)
            s, todo, out = {m0: 0}, [m0], {}
            while todo:
                a = todo.pop()
                for r, g in enumerate(fwd):
                    for u, i in enumerate(a):
                        for j, _ in g.get(i, ()):
                            o = (r, tuple(sorted((*a[:u], j, *a[u + 1:]))))
                            if o not in out:
                                out[o] = len(out)
                                for u2, j2 in enumerate(o[1]):
                                    for i2 in back[r].get(j2, ()):
                                        z = tuple(sorted((*o[1][:u2], i2, *o[1][u2 + 1:])))
                                        if z not in s:
                                            s[z] = len(s)
                                            todo.append(z)
            big = np.zeros((max(len(out), 1), len(s)))
            for a, col in s.items():
                for r, g in enumerate(fwd):
                    for u, i in enumerate(a):
                        for j, z in g.get(i, ()):
                            big[out[(r, tuple(sorted((*a[:u], j, *a[u + 1:]))))], col] += float(z)
            w, v = np.linalg.eigh(big.T @ big)
            inv = v[:, w < 1e-9]
            if not inv.size or np.abs(inv[0]).max() < 1e-7:
                stat["zero by the symmetry"] += 1
                continue
            gone = [s[a] for a in s if a in old and a not in now]
            if gone:
                w, v = np.linalg.eigh(inv[gone].T @ inv[gone])
                inv = inv @ v[:, w < 1e-9]
            stat["zero because partners in the same invariant are zeros already taken out" if not inv.size or np.abs(inv[0]).max() < 1e-7 else "not explained"] += 1
        print(which, nm, "terms", len(tie.t), "put to zero", len(bad), "looked at", dict(stat), flush=True)


def table(dest, *files):
    """The outputs of m1 in short form: per draw and version, N without mass, Dirac masses, seesaw, lightest massive N, largest |M g| / |M| |g|, check 13."""
    out = {}
    for f in files:
        d = json.load(open(f))
        out[os.path.basename(f)[:-5]] = {"point": d["point"], "degree": d["degree"], "eaten": d["Goldstone vectors on the odd N"], "draws": {
            os.path.basename(s): {k: {"N without mass": r[k]["N without mass"], "Dirac eV": [float(f"{z:.4g}") for z in r[k]["Dirac eV"]], "light eV": [float(f"{z:.4g}") for z in r[k]["light eV"]], "seesaw eV": [float(f"{z:.3g}") for z in r[k]["seesaw eV"]],
                      "lightest massive N GeV": r[k]["lightest massive N GeV"], "|M g|": float(f"{max(r[k]['|M g| / |M| |g|']):.2g}"), "13": r[k]["13"]} for k in ("published", "complement", "drawn", "invariant")} for s, r in d["draws"].items()}}
    with open(dest, "w") as h:
        json.dump(out, h, separators=(",", ":"))


if __name__ == "__main__":
    {f.__name__: f for f in (toy, programs, m1, blocks, filling, pairs, forced, table)}[sys.argv[1]](*sys.argv[2:])
