"""Lowest orders of the Yukawas and of the masses of the extra pairs in the Z6-I models without
supersymmetry (task z6i-yukawa-orders). States and labels: e6_z6i_states.py.

Tree amplitude f f' (H) s_1 ... s_n with N scalars (H included): pictures -1/2, -1/2, -1, 0, ... , so
N - 1 picture changes, each adds a term of the internal supercurrent
    psi^(+-i) d X^(-+i) = sum over roots alpha of E6 of c^i_alpha exp(+-i e_i.H) exp(i alpha.X').
Exact selection rules (all abelian):
    * 14 charges q, sector a mod 6 and k mod 2 add to zero;
    * (P, r) of the fields plus N - 1 steps (alpha, +-e_i) add to zero, with a simple pole
      step.(P, r) = -1 on the field that carries it, for every choice of the scalar left at -1;
    * (contact) two scalars with k.psi instead of a step: N - 3 steps, no pole condition. Such a term
      needs a massless exchange to survive at zero momentum; it is kept to have a true lower bound.
Nothing else is imposed and no coefficient is computed: every order is a LOWER bound.
`span` says if any order allows a term (integer span of the labels of the vevs and the steps).
"""

import itertools
from collections import defaultdict

import e6_z6i_states as st
import numpy as np

EPS = 1e-3
FERMIONS = {"Q": ((0, 1, 1), 1), "Qb": ((0, -1, -1), -1), "u": ((0, -1, 0), -4), "ub": ((0, 1, 0), 4),
            "d": ((0, -1, 0), 2), "db": ((0, 1, 0), -2), "L": ((0, 0, 1), -3), "Lb": ((0, 0, -1), 3),
            "e": ((0, 0, 0), 6), "eb": ((0, 0, 0), -6), "N": ((0, 0, 0), 0),
            "T": ((0, 0, 2), 0), "Tb": ((0, 0, -2), 0), "O": ((1, 1, 0), 0), "Ob": ((-1, -1, 0), 0),
            "X": ((0, 1, 1), -5), "Xb": ((0, -1, -1), 5)}
SCALARS = {"Hu": ((0, 0, -1), 3), "Hd": ((0, 0, -1), -3), "S": ((0, 0, 0), 0),
           "Hu+": ((0, 0, 1), 3), "D": ((0, -1, 0), 2), "D+": ((0, 1, 0), -2),
           "D4": ((0, -1, 0), -4), "e~": ((0, 0, 0), 6), "Q~": ((0, 1, 1), 1)}


def steps():
    R = st.right()
    out = []
    for i in range(3):
        for sg in (1, -1):
            sj = -sg * (1 if i < 2 else -1)
            for al in sj * R.roots[R.weight[i] > 1e-9]:
                r = np.zeros(3)
                r[i] = sg
                out.append((al, r))
    a, r = (np.array(x) for x in zip(*out, strict=True))
    t = a @ R.v + r @ st.V[1:]
    assert st.near(t).all()                                    # invariant under the twist
    return a, r


class Orders:
    """fermions of one chirality and scalars of a model with a frame (a, b, w, F) and sign."""

    def __init__(self, m, frame, sign):
        s, R = m.s, st.right()
        a, b, w, f = frame
        q = s["q"]
        lab = np.round(np.stack([2 * q @ a, 2 * q @ b, 2 * q @ w], 1)).astype(int)
        y = 6 * q @ f - 4 * lab[:, 0] - 2 * lab[:, 1] - 3 * lab[:, 2]
        self.lab, self.y, self.s = lab, y, s
        r0 = np.round(2 * s["r"][:, 0]).astype(int)
        self.type = 2                                          # 1: contact terms count too
        from e6_z6i_scan import euclid, proj, space
        b14 = euclid(proj(space(m.row["case"]).b))
        qi = 216 * q @ b14.T
        ri, pi = 6 * s["r"][:, 1:], 6 * s["P"] @ R.simple.T
        for x in (qi, ri, pi):
            assert np.abs(x - np.round(x)).max() < 1e-2, np.abs(x - np.round(x)).max()
        self.G = np.round(np.hstack([qi, s["a"][:, None], s["k"][:, None]])).astype(np.int64)
        self.D = np.round(np.hstack([pi, ri])).astype(np.int64)
        al, r = steps()
        self.step = np.round(np.hstack([6 * al @ R.simple.T, 6 * r])).astype(np.int64)
        gi = np.linalg.inv(R.simple @ R.simple.T)
        met = np.zeros((9, 9))
        met[:6, :6], met[6:, 6:] = gi, np.eye(3)
        self.poles = [np.flatnonzero(np.abs(row + 36) < 1e-3) for row in self.D @ met @ self.step.T]
        assert (self.D[r0 == 0] @ met @ self.step.T > -36 - 1e-3).all()
        rng = np.random.default_rng(1)
        self.w = rng.integers(1, 2**40, 14)
        self.w5 = rng.integers(1, 2**40, 9)
        self.hd, self.walks = self.D @ self.w5, {}
        F, S = r0 == sign, r0 == 0
        self.f = {k: self.pick(F, *v) for k, v in FERMIONS.items()}
        self.b = {k: self.pick(S, *v) for k, v in SCALARS.items()}
        self.vev = self.b["S"]
        self.sums = {0: {(0, 0, 0): [()]}}
        # n-step sums by hash
        self.reach = [{0}]
        h = self.step @ self.w5
        self.hstep = h
        x = np.zeros(1, np.int64)
        for _ in range(3):
            x = np.unique((x[:, None] + h[None]).ravel())
            self.reach.append(set(x.tolist()))

    def pick(self, on, l, y):  # noqa: E741
        return np.flatnonzero(on & (self.lab == l).all(1) & (np.abs(self.y - y) < EPS))

    def key(self, g):
        return int(g[:14] @ self.w), int(g[14] % 6), int(g[15] % 2)

    def table(self, n):
        """{gauge key of the sum of n singlets: list of index tuples}."""
        if n not in self.sums:
            out = defaultdict(list)
            v = self.vev
            x = np.array(list(itertools.combinations_with_replacement(range(len(v)), n)))
            g = self.G[v[x]].sum(1)
            k0, k1, k2 = g[:, :14] @ self.w, g[:, 14] % 6, g[:, 15] % 2
            for i, t in enumerate(zip(k0.tolist(), k1.tolist(), k2.tolist(), strict=True)):
                out[t].append(tuple(v[x[i]].tolist()))
            self.sums[n] = out
        return self.sums[n]

    def allowed(self, fields, scalars):
        """0 no, 1 only the contact type, 2 with steps on poles."""
        d = self.D[[*fields, *scalars]].sum(0)
        n = len(scalars) - 1
        h = -int(d @ self.w5)
        if h in self.reach[n] and all(self.walk(h, [x for j, x in enumerate(scalars) if j != i])
                                      for i in range(n + 1)):
            return 2
        return int(n >= 2 and h in self.reach[n - 2])

    def walk(self, h, rest):
        if not rest:
            return h == 0
        return any(self.walk(h - int(self.hstep[i]), rest[1:]) for i in self.poles[rest[0]])

    def terms(self, fields, higgs, n):
        """Allowed sets of n vevs: [(type, vevs)]."""
        g = self.G[[*fields, *higgs]].sum(0)
        out = []
        for v in self.table(n).get(self.key(-g), ()):
            if t := self.allowed(fields, [*higgs, *v]):
                out.append((t, v))
        return out

    def lowest(self, fields, higgs, top=3, kind=2):
        """The order of `order`, without the list of terms."""
        g = self.key(-self.G[[*fields, *higgs]].sum(0))
        d = int(self.D[[*fields, *higgs]].sum(0) @ self.w5)
        for n in range(0 if higgs else 1, top + 1):
            m = n + len(higgs) - 1
            for v in self.table(n).get(g, ()):
                h = -d - sum(int(self.hd[i]) for i in v)
                if kind == 1 and m >= 2 and h in self.reach[m - 2]:
                    return n
                if h not in self.reach[m]:
                    continue
                key = h, *higgs, *v
                if key not in self.walks:
                    self.walks[key] = self.allowed(fields, [*higgs, *v]) == 2
                if self.walks[key]:
                    return n
        return None

    def order(self, fields, higgs, top=3, kind=2):
        """(lowest order with a term of at least this type, its terms), or (None, [])."""
        for n in range(0 if higgs else 1, top + 1):
            t = [v for k, v in self.terms(fields, higgs, n) if k >= kind]
            if t:
                return n, t
        return None, []

    def span(self, vevs=None):
        """Function: labels -> True if some order allows the term."""
        from strings4d.leech import _int_row_reduce
        v = self.vev if vevs is None else np.array(vevs)
        rows = [[*self.G[i], *self.D[i], 1] for i in v]
        rows += [[0] * 16 + list(s) + [1] for s in self.step]
        z = [0] * 26
        for i, k in ((14, 6), (15, 2), (25, 2)):
            z2 = z.copy()
            z2[i] = k
            rows.append(z2)
        h, _, r = _int_row_reduce([[int(x) for x in row] for row in rows])
        h = [(next(i for i, t in enumerate(x) if t), [int(t) for t in x]) for x in h[:r]]

        def has(fields, higgs):
            x = [int(t) for t in [*self.G[[*fields, *higgs]].sum(0), *self.D[[*fields, *higgs]].sum(
                0), len(higgs) + 1]]
            for k, row in h:
                if x[k] % row[k]:
                    return False
                c = x[k] // row[k]
                x = [a - c * b for a, b in zip(x, row, strict=True)]
            return not any(x)
        return has


# ------------------------------------------------------------------ hierarchy with all vevs ~ eps

BIG, NO = 1000., 1e6


def cost(o, has, rows, cols, higgs, top):
    """Matrix of lowest orders; top + 1 if only a higher order is allowed, NO if none is."""
    m = np.full((len(rows), len(cols)), NO)
    for i, x in enumerate(rows):
        for j, y in enumerate(cols):
            n = o.lowest((x, y), higgs, top, o.type)
            m[i, j] = n if n is not None else top + 1 if has((x, y), higgs) else NO
    return m


def match(m, free):
    """Cheapest matching that leaves `free` rows and columns (of a square problem) unmatched."""
    from scipy.optimize import linear_sum_assignment
    n = len(m)
    x = np.zeros((n + free, n + free))
    x[:n, :n], x[n:, n:] = m, NO
    i, j = linear_sum_assignment(x)
    c = x[i, j].sum()
    return c if c < NO else np.inf


def square(yuk, mass_l, mass_r):
    """[[yuk, mass_l], [mass_r, none]]: rows left fermions + anti-right, columns right + anti-left."""
    return np.block([[yuk + BIG, mass_l], [mass_r, np.full((len(mass_r), mass_l.shape[1]), NO)]])


def exponents(yuk, mass_l, mass_r, keep=None):
    """Powers of eps of the three light masses, heaviest first (lower bounds, generic numbers)."""
    m = square(yuk, mass_l, mass_r)
    assert m.shape[0] == m.shape[1]
    if keep is not None:                                      # only one light left fermion couples
        m = m.copy()
        m[[i for i in range(len(yuk)) if i != keep], :yuk.shape[1]] = NO
        c = [match(m, 3), match(m, 2)]
        return [c[1] - c[0] - BIG]
    c = [match(m, k) for k in (3, 2, 1, 0)]
    return [y - x - BIG if y < np.inf else np.inf for x, y in itertools.pairwise(c)]


def conjugate(o, hu, w):
    """Index of the component T = -1/2 of H* for the component T = -1/2 (hu) of H."""
    q = -(o.s["q"][hu] + w)
    r, p = -o.s["r"][hu], -o.s["P"][hu]
    ok = (np.abs(o.s["q"] - q).max(1) < EPS) & (np.abs(o.s["r"] - r).max(1) < EPS)
    ok &= (np.abs(o.s["P"] - p).max(1) < EPS)
    (i,) = np.flatnonzero(ok)
    assert i in o.b["Hd"]
    return int(i)


def coloured_partners(o, hu, roots):
    """Coloured scalars in the same gauge multiplet as the doublet component hu."""
    s = o.s
    same = (np.abs(s["r"] - s["r"][hu]).max(1) < EPS) & (np.abs(s["P"] - s["P"][hu]).max(1) < EPS)
    same &= (s["a"] == s["a"][hu]) & (s["k"] == s["k"][hu])
    cand, seen, todo = np.flatnonzero(same), {hu}, [hu]
    for x in todo:
        d = s["q"][cand][:, None] - s["q"][x][None, None] - roots[None]
        for i in cand[(np.abs(d).max(2) < EPS).any(1)].tolist():
            if i not in seen:
                seen.add(i)
                todo.append(i)
    return sorted({(tuple(map(int, o.lab[i])), round(float(o.y[i]))) for i in seen}), len(seen)


def hierarchy(o, w, top=2):
    """Per Higgs doublet: exponents of up, down and charged leptons, V_tb exponent, tables."""
    has, f = o.span(), o.f
    mass = {k: cost(o, has, f[k + "b"], f[k], (), 3) for k in "Qude"}
    mass["L"] = cost(o, has, f["L"], f["Lb"], (), 3)
    mass["Q"] = mass["Q"].T if len(f["Qb"]) else np.zeros((len(f["Q"]), 0))
    out = []
    for hu in o.b["Hu"]:
        hd = conjugate(o, hu, w)
        y = {"up": (cost(o, has, f["Q"], f["u"], (hu,), top), mass["Q"], mass["u"]),
             "down": (cost(o, has, f["Q"], f["d"], (hd,), top), mass["Q"], mass["d"]),
             "lepton": (cost(o, has, f["L"], f["e"], (hd,), top), mass["L"], mass["e"])}
        x = {k: exponents(*v) for k, v in y.items()}
        nq = len(f["Q"])
        ut, dt = ([exponents(*y[k], keep=q)[0] for q in range(nq)] for k in ("up", "down"))
        vtb = min(a - min(ut) + b - min(dt) for a, b in zip(ut, dt, strict=True))
        out.append({"hu": int(hu), "hd": hd, "sector": (int(o.s["a"][hu]), int(o.s["k"][hu])), **x,
                    "up by Q": ut, "down by Q": dt, "V_tb": vtb, "tables": y})
    return out, mass


def supersymmetric_control(m):
    """For the N = 1 parent (states.Model(row, susy=True)): cubic Yukawas f f s must be symmetric in
    the three chiral multiplets, and three scalars must not couple at zero momentum. Returns (cubic
    terms of the superpotential, asymmetric ones, scalar trilinears allowed by the rules)."""
    s, R = m.s, st.right()
    r0 = np.round(2 * s["r"][:, 0]).astype(int)

    def lab(on, shift=0.):
        x = np.hstack([1e3 * s["q"][on], 1e3 * s["P"][on] @ R.simple.T, 1e3 * (s["r"][on, 1:]
                       + shift)])
        return x, s["a"][on]

    def key(x, a):
        return (*np.round(x / 5).astype(int).tolist(), int(a) % 6)
    fx, fa = lab(r0 == 1)
    sx, sa = lab(r0 == 0)
    scal = {key(x, a) for x, a in zip(sx, sa, strict=True)}
    # the scalar partner of a left-handed fermion: r + (1/2, 1/2, 1/2) times a sign
    best = None
    for h in (.5, -.5):
        t = np.hstack([np.zeros(24), np.full(3, 1e3 * h)])
        on = [i for i in range(len(fx)) if key(fx[i] + t, fa[i]) in scal]
        if best is None or len(on) > len(best[1]):
            best = t, on
    t, on = best
    fx, fa = fx[on], fa[on]                                    # chiral multiplets, no gauginos
    fer = {key(x, a) for x, a in zip(fx, fa, strict=True)}
    terms, bad = set(), 0
    for i in range(len(fx)):
        for j in range(i, len(fx)):
            z, a = -fx[i] - fx[j], -fa[i] - fa[j]
            if key(z, a) in scal:                              # f f s with s the partner of z - t
                k = key(z - t, a)
                bad += k not in fer
                terms.add(tuple(sorted((key(fx[i], fa[i]), key(fx[j], fa[j]), k))))
    al, r = steps()
    step = np.hstack([np.zeros((len(al), 18)), 1e3 * al @ R.simple.T, 1e3 * r])
    met = np.zeros((9, 9))
    met[:6, :6], met[6:, 6:] = np.linalg.inv(R.simple @ R.simple.T), np.eye(3)
    pole = [set(np.flatnonzero(np.abs(x[18:] @ met @ step[:, 18:].T / 1e6 + 1) < 1e-3).tolist())
            for x in sx]
    where = {key(x, a): i for i, (x, a) in enumerate(zip(sx, sa, strict=True))}
    tri = 0
    for i in range(len(sx)):
        for n in pole[i]:
            for j in range(i, len(sx)):
                if n in pole[j]:
                    k = where.get(key(-sx[i] - sx[j] - step[n], -sa[i] - sa[j]))
                    tri += k is not None and k >= j and n in pole[k]
    return len(terms), bad, tri
