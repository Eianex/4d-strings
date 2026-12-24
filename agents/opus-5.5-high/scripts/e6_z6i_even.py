"""Two-point functions of e6_z6i_twopoint for all sectors: `function(S, a, k, fields)`.

`Two` (sectors theta^3 h^k): the left twist fields as in `Odd`, pairs (theta^(2i) h^al,
theta^(2j) h^be) as explicit shifts, and translations of z by 1 and tau for theta^3.
`Even` (sectors theta^2 and untwisted): V = exp(i P.X_L) times the right part, P^2 = 2. With g the
element inserted in time and theta V the image of V,
    sum over pairs of <V_phys V_phys^+> = E(z) + O(z) + images of O under S and S T,
    E  pairs with even powers of theta: full 22-dim. lattice sum with source P,
    O  (theta^even, theta^odd): only p with p_perp = 0, factor f^(P_perp^2),
       f = theta1'(0) theta4(z) / (theta1(z) theta4(0)) at 2 tau;
       if P_perp is not 0 also the same function at z + tau, which is <(theta V) V^+>.
The phase of every pair is fixed by its partition function (engine).
"""

import e6_no_susy as en
import e6_scalar_masses_2532 as sm
import e6_scalar_masses_theta as st
import e6_vacuum_energy as ve
import e6_z6i_right as rr
import e6_z6i_twopoint as tp
import numpy as np

G24 = tp.G24
V = np.array([0, 1 / 6, 1 / 6, -1 / 3])
AB = [(al, be) for al in (0, 1) for be in (0, 1)]


def partition(S):
    """Vacuum of the engine, for the phases of the pairs."""
    if not hasattr(S, "vac"):
        S.vac = ve.Vacuum(en.Split(S.d["orb"], S.d["d"], S.s))
    return S.vac


def pair_value(S, a, al, b, be, tau):
    rep, word = partition(S).table[a, al, b, be]
    return S.vac.value(rep, ve.act(word, tau))


UNIT = [(1., np.zeros(4), np.zeros(6))]


def phase(S, left, a, al, b, be):
    """Phase of the pair (theta^a h^al, theta^b h^be), a even: engine / explicit sum at z = 0.
    For H.D integer it is e(-(a b H^2 + al be D^2)/2) s^(a be + b al), H = (h; v, v'), D = (delta;
    (1, 0, 0, 0)), s = torsion (checked); a pair with zero partition function takes that value."""
    memo = S.__dict__.setdefault("phases", {})
    key = a % 6, al, b % 6, be
    if key == (0, 0, 0, 0):
        return 1.
    if key not in memo:
        hh = S.h @ G24 @ S.h - V @ V - S.R.v @ S.R.v
        hd, dd = S.h @ G24 @ S.delta, S.delta @ G24 @ S.delta - 1
        assert abs(hd - round(hd)) < 1e-6
        want = np.exp(-1j * np.pi * (a * b * hh + al * be * dd))
        memo[key] = want * S.s**(a * be + b * al)
        for tau in (.137 + 1.21j, .31 + .93j):
            z = np.zeros(1, complex)
            r = np.conj(tp.right_theta(S, UNIT, z, tau, al, be, a, b)[0])
            e = ve.eta(tau)
            if b % 2:
                x = left.fixed(z, tau, al, be, a, b)[0, 0]
                x = x * (2 * e / sm.th(.5, 0, 0, tau))**4 / e**14
            else:
                x = left.zero(tau, al, be, a, b) / e**22
            x = (x * r).sum() / np.conj(e)**10 / abs(e)**4 / tau.imag
            y = pair_value(S, a, al, b, be, tau)
            if abs(y) < 1e-6:
                assert abs(x) < 1e-6
                continue
            assert abs(y / x - memo[key]) < 1e-8, (key, y, x, memo[key])
            break
    return memo[key]


class LeftEven(tp.LeftTwisted):
    """Left lattice sums for exponentials P = q + p_perp."""

    def __init__(self, S, P):
        self.P = np.array(P)
        super().__init__(S, (self.P + self.P @ S.sigma) / 2)
        self.perp = (self.P - self.P @ S.sigma) / 2
        self.p2 = np.round(np.einsum("ni,ij,nj->n", self.perp, G24, self.perp), 6)
        _, on, self.which = np.unique(np.round(self.perp, 6), axis=0, return_index=True,
                                      return_inverse=True)
        self.src = self.perp[on]
        self.which = self.which.ravel()

    def zero(self, tau, al, be, fa, fb):
        q, self.q = self.q, np.zeros((1, 24))
        out = super().__call__(np.zeros(1, complex), np.array([tau]), tau, al, be, fa, fb)[0, 0]
        self.q = q
        return out

    def even(self, z, tau, al, be, fa, fb):
        """(z, fields, 3)."""
        S = self.S
        nu = be * S.delta + fb * S.h
        out = np.zeros((len(z), len(self.q), 3), complex)
        for c, (cl, ct, grp, (n1, n2), pos, pu, pi) in enumerate(self.table(al, fa)):
            val = S.lp.sums(cl, self.q, z, tau, nu if be or fb else None)

            def per(s, ct=ct, pu=pu):
                vt = S.tp.sums(ct, self.src[s:s + 1], z, tau)
                return np.prod([vt[j][:, 0, pu[:, j]] for j in range(4)], 0).T    # class, z
            part = []
            for g, ks in zip(grp, (range(3), range(3, 7)), strict=True):
                t = 1
                for j, k in enumerate(ks):
                    t = t * val[k][..., g[:, j]]
                part.append(t)
            for s in range(len(self.src)):
                on = self.which == s
                W = self.matrices((al, fa, c, s), z, lambda s=s, per=per: per(s), (n1, n2), pos,
                                  pi)
                out[:, on, (c * S.first) % 3] = ((part[0][:, on] @ W) * part[1][:, on]).sum(2)
        return out

    def fixed(self, z, tau, al, be, fa, fb):
        """(z, fields, 3): p with p_perp = 0."""
        S = self.S
        nu = be * S.delta + fb * S.h
        key = "fix", al, fa
        if key not in self.memo:
            out = []
            for c in range(3):
                x = S.reps + c * S.glue
                on = np.ones(len(x), bool)
                for co in S.tp.co:
                    y = x @ co
                    on &= np.abs(y - np.round(y)).max(1) < 1e-6
                # remove the reversed part (a sum of the planes), then classes without repetition
                x = x[on]
                x = (x + x @ S.sigma) / 2 + al * S.delta + fa * S.h
                cl = S.lp.classes(x)
                k = np.unique(np.stack([i for _, i in cl], 1), axis=0)
                out.append((cl, k))
            self.memo[key] = out
        out = np.zeros((len(z), len(self.q), 3), complex)
        for c, (cl, k) in enumerate(self.memo[key]):
            if not len(k):
                continue
            val = S.lp.sums(cl, self.q, z, tau, nu)
            t = 1
            for j in range(7):
                t = t * val[j][..., k[:, j]]
            out[..., (c * S.first) % 3] = t.sum(-1)
        return out


def bose(z, tau):
    return sm.dth1(1, 0, tau) / sm.th1(z, tau)


def flat(z, tau):
    """f of the header, any z: theta functions centred, z f(z) -> 1 at z = 0 (until 24 Dec 2026
    there was a factor of i too much here, which removed O for the fields with p_perp^2 = 1)."""
    t = 2 * tau
    return bose_any(z, t) * tp.th1d(0, -1, z, t) / sm.th(0, .5, 0, t)


class Even:
    def __init__(self, S, a, fields):
        """fields: [(P, r, p')] of the sector theta^a, a = 0 or 2."""
        self.S, self.left = S, LeftEven(S, [f[0] for f in fields])
        self.fields, self.kinds = fields, {}
        for i, (_, r, p) in enumerate(fields):
            k = tuple(np.round(np.r_[r, p], 6))
            self.kinds.setdefault(k, []).append(i)
        self.terms = {}
        for k, i in self.kinds.items():
            _, r, p = fields[i[0]]
            self.terms[k] = [(x[0, 0].real, r2, w) for x, r2, w in tp.right_terms(S, r, [p])]

    def combine(self, t, z, tau, al, be, fa, fb):
        out = np.empty(t.shape[:2], complex)
        for k, i in self.kinds.items():
            r = np.conj(tp.right_theta(self.S, self.terms[k], z, tau, al, be, fa, fb))
            out[:, i] = np.einsum("zqc,zc->zq", t[:, i], r)
        return out

    def E(self, z, tau, pairs):
        e, out = ve.eta(tau), 0
        pre = (bose(z, tau)**2 * np.conj(bose(z, tau)**2) / e**22 / np.conj(e)**10 / abs(e)**4
               / tau.imag)
        for a, al, b, be in pairs:
            ph = phase(self.S, self.left, a, al, b, be)
            if ph:
                t = self.left.even(z, tau, al, be, a, b)
                out = out + ph * self.combine(t, z, tau, al, be, a, b)
        return out * pre[:, None]

    def D(self, z, tau, pairs):
        e, out, u = ve.eta(tau), 0, bose_any(z, tau)
        left = (2 * e / sm.th(.5, 0, 0, tau))**4 / e**14
        pre = left * np.conj(u**2) / np.conj(e)**10 / abs(e)**4 / tau.imag
        p2 = self.left.p2
        osc = u[:, None]**np.round(2 - p2).astype(int) * flat(z, tau)[:, None]**np.round(
            p2).astype(int)
        for a, al, b, be in pairs:
            ph = phase(self.S, self.left, a, al, b, be)
            if ph:
                t = self.left.fixed(z, tau, al, be, a, b)
                out = out + ph * self.combine(t, z, tau, al, be, a, b)
        return out * osc * pre[:, None]

    def O(self, z, tau, pairs):                                          # noqa: E743
        moved = np.where(self.left.p2 > 1e-6, 1., 0.)
        return self.D(z, tau, pairs) + self.D(z + tau, tau, pairs) * moved

    def full(self, z, tau, susy=False):
        z = np.asarray(z)
        al = [(0, 0)] if susy else AB[1:]
        pe = [(a, x, b, y) for a in (0, 2, 4) for b in (0, 2, 4) for x, y in al]
        po = [(a, x, b, y) for a in (0, 2, 4) for b in (1, 3, 5) for x, y in al]
        out = self.E(z, tau, pe) + self.O(z, tau, po)
        for k in (0, 1):
            w = tau + k
            out = out + self.O(z / w, -1 / w, po) / abs(w)**4
        return out / 12


def bose_any(z, tau):
    """theta1'(0)/theta1(z) with a centred sum; sm.th1 has the sign of -theta[1/2, 1/2]."""
    x = tp.th1d(.5, -1, z, tau)
    c = sm.th1(np.array([.1 + .1j]), tau)[0] / tp.th1d(.5, -1, np.array([.1 + .1j]), tau)[0]
    return sm.dth1(1, 0, tau) / (c * x)


class Two:
    """Sectors theta^3 h^k; fields: [(q, r, p')]."""

    def __init__(self, S, k, fields):
        self.S, self.k = S, k
        self.left = tp.LeftTwisted(S, np.array([f[0] for f in fields]))
        self.aux = LeftEven(S, [fields[0][0]])
        self.kinds, self.terms = {}, {}
        for i, (_, r, p) in enumerate(fields):
            self.kinds.setdefault(tuple(np.round(np.r_[r, p], 6)), []).append(i)
        for key, i in self.kinds.items():
            _, r, p = fields[i[0]]
            self.terms[key] = [(x[0, 0].real, r2, w) for x, r2, w in tp.right_terms(S, r, [p])]

    def block(self, Z, tau, pairs, fr):
        got = [fr(complex(z), [.5]) for z in Z]
        z = np.array([x for x, _ in got])
        Pi, A = (np.array([g[.5][i] for _, g in got]) for i in (0, 1))
        e, u = ve.eta(tau), bose_any(z, tau)
        pre = u**2 / A**4 * np.conj(u**2) / e**22 / np.conj(e)**10 / abs(e)**4 / tau.imag
        out = 0
        for a, al, b, be in pairs:
            ph = phase(self.S, self.aux, a, al, b, be)
            if not ph:
                continue
            t = self.left(z, Pi, tau, al, be, a, b)
            v = np.empty(t.shape[:2], complex)
            for k, i in self.kinds.items():
                r = np.conj(tp.right_theta(self.S, self.terms[k], z, tau, al, be, a, b))
                v[:, i] = np.einsum("zqc,zc->zq", t[:, i], r)
            out = out + ph * v
        return out * pre[:, None]

    def full(self, z, tau, pairs=None, batch=12):
        z, fr = np.asarray(z), st.Frame(tau, 2)
        pairs = pairs or [(a, x, b, y) for a in (0, 2, 4) for b in (0, 2, 4) for x, y in AB
                          if self.k or x or y]
        Z = np.concatenate([z + a + b * tau for a in (-1, 0) for b in (-1, 0)])
        v = np.concatenate([self.block(Z[i:i + batch], tau, pairs, fr)
                            for i in range(0, len(Z), batch)])
        return v.reshape(4, len(z), -1).sum(0) / 12


def exponentials(S, a, q):
    """[(P, class c')] with P in L* + a h, P^2 = 2 and projection q on I."""
    from verify_610_hamiltonian import short
    out = []
    low = np.vstack(S.perp)
    g = low @ G24 @ low.T
    base, gi = S.d["base"], S.d["gi"]
    for c in range(3):
        x = S.reps + c * S.glue + a * S.h
        par = (x + x @ S.sigma) / 2 - q
        co = par @ G24 @ base.T @ gi                            # I is orthogonal to L_perp
        x = x[np.abs(co - np.round(co)).max(1) < 1e-5]
        if not len(x):
            continue
        t = ((x - x @ S.sigma) / 2) @ G24 @ low.T @ np.linalg.inv(g)
        want = 2 - q @ G24 @ q
        t = np.round((t % 1) * 20736) / 20736 % 1
        for y in np.unique(t, axis=0):
            v = short(g, y, want + 1e-6)
            v = v[np.abs(np.einsum("ni,ij,nj->n", v, g, v) - want) < 1e-5]
            out += [(q + n @ low, (c * S.first) % 3) for n in v]
    return out


def right_states(S, a, k, q, r, c):
    """p' of class c + a v' allowed by theta^2 = 1."""
    h, v = S.h @ G24, S.R.v
    norm = S.h @ h - V @ V - v @ v
    out = []
    for p in rr.shortest(S.R, a, 1 - r @ r)[c]:
        t = 2 * (h @ q - V @ r - v @ p) - a * norm - k * h @ S.delta
        if abs(t - round(t)) < 1e-6:
            out.append(p)
    return out


def theta_phase(S, a, P, r, p):
    """Phase of theta on V (a = 0, 2) up to the lift of theta^2 on the vacuum, in turns."""
    v = S.R.v
    norm = S.h @ G24 @ S.h - V @ V - v @ v
    return (S.h @ G24 @ P - V @ r - v @ p - a * norm / 2) % 1


def content(S, a, k, fields):
    """[(index of the field, (P or q, r, p'))]: the independent states of each field."""
    out = []
    for i, (q, r, c, n) in enumerate(fields):
        if a == 3:
            ps = right_states(S, a, k, q, r, c)
            assert len(ps) == n == 1
            out.append((i, (q, r, ps[0])))
            continue
        seen, mine = set(), []
        for P, c1 in exponentials(S, a, q):
            key = tuple(np.round(P, 5) + 0.)
            if key in seen:
                continue
            seen |= {key, tuple(np.round(P @ S.sigma, 5) + 0.)}
            split = np.abs(P - P @ S.sigma).max() > 1e-6
            for p in right_states(S, a, k, P, r, c1) if a else [np.zeros(6)]:
                t = theta_phase(S, a, P, r, p)
                if split or min(t, 1 - t) < 1e-6:
                    mine.append((P, r, p))
        assert len(mine) == n, (a, k, n, len(mine), [theta_phase(S, a, *m) for m in mine])
        out += [(i, m) for m in mine]
    return out


def distinct(S, a, fields):
    """(fields, states) with one state for each value of the phase of theta: states of one charge
    with the same phase are degenerate, and the terms between different p' vanish (checked)."""
    new, states = [], []
    todo = {}
    for i, m in content(S, a, 0, fields):
        todo.setdefault((i, round(12 * theta_phase(S, a, *m)) % 12), []).append(m)
    for (i, t), m in todo.items():
        q, r, _, _ = fields[i]
        new.append((q, r, t, len(m)))                          # the class entry becomes the phase
        states.append(m[0])
    return new, states


def function(S, a, k, fields):
    """func(z, tau) -> (points, fields): (1/12) sum over the pairs. For a = 0, 2 the list `fields`
    is replaced in place by the one of `distinct`."""
    if a == 1:
        r = fields[0][1]
        assert all(np.abs(f[1] - r).max() < 1e-9 for f in fields)
        odd = tp.Odd(S, k, [f[0] for f in fields], r, [f[2] for f in fields])
        # theta alone is supersymmetric: the pairs without h vanish for k = 0
        pairs = ((0, 1), (1, 0), (1, 1)) if k == 0 else ((0, 0), (0, 1), (1, 0), (1, 1))
        return lambda z, tau: odd.full(z, tau, pairs)
    if a == 3:
        return Two(S, k, [m for _, m in content(S, a, k, fields)]).full
    new, states = distinct(S, a, fields)
    fields[:] = new
    return Even(S, a, states).full
