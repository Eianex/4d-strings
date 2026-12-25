# ruff: noqa: E501
r"""Phase of the twist fields in every picture: the invariant bilinear form of the twisted module (task twist-phase).

The twisted ground states |b>, b in one coset C of N-even momenta (all pictures, bosons and fermions), carry the
operators c_P of higher_couplings_algebra. The out state of the vertex operator with ket |a> is  kappa(a) <<K0 - a|.
Invariance (BPZ conjugation, V_P(z)^+ = e(s_P / 2) z^(-2h) zbar^(-2hbar) V_P(1/z), s_P = P^2/2 + q_P the spin) gives
  kappa(a + e_P) = kappa(a) + c(P, K0 - a - e_P) - c(P, a) - s_P / 2      (mod 1, P even),
so kappa is fixed on the fermionic momenta by one constant (the one of the cubics T T E, Amplitude.kappa) and on
the bosonic momenta by one more constant rho. rho is fixed by supersymmetry: a quartic with two twist fields
must be the same with the twist fields as fermions (pictures -1/2, -1/2; -1, 0) or as bosons (0, -1; -1/2, -1/2).
"""

import itertools
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
from higher_couplings_algebra import S
from higher_couplings_amplitude import FourTwist, e1, rat


class Form:
    def __init__(self, amp, rho=Fr(0)):
        self.amp, self.al = amp, amp.al
        t = amp.T[0]
        a, ph = amp.tket(t, 1)                                 # Amplitude.kappa is the whole out phase of the spin + fermion
        self.ref = {1: (a, (amp.kappa[t] - ph) % 1), 0: (amp.al.vec(t), Fr(rho))}
        self.cache = {}

    def spin(self, n):
        al = self.al
        q = Fr((n @ al.b)[33] / S).limit_denominator(4)
        return Fr(int(n @ al.g @ n), 2) + q

    def step(self, a, n):
        """kappa(a + e_n) - kappa(a)."""
        al = self.al
        s = self.spin(n)
        assert s.denominator == 1, "odd operator"
        return (al.c(n, self.amp.K0 - a - al.e(n @ al.b)) - al.c(n, a) - s / 2) % 1

    def kappa(self, a):
        key = tuple(np.round(a).astype(int))
        if key not in self.cache:
            f = int(round(2 * a[33] / S)) % 2
            a0, k0 = self.ref[f]
            self.cache[key] = (k0 + self.step(a0, self.amp.section(a - a0))) % 1
        return self.cache[key]

    def check(self, tries=3, seed=1):
        """(fermionic out states that differ from Amplitude.kappa, path dependences found)."""
        amp, al = self.amp, self.al
        rng = np.random.default_rng(seed)
        nk = al.rank - al.ns
        bad = sum((self.kappa(amp.tket(i, 1)[0]) + amp.tket(i, 1)[1]) % 1 != amp.kappa[i] % 1 for i in amp.T)
        path = 0
        for i in amp.T:
            for a0 in (amp.tket(i, 1)[0], al.vec(i)):
                j = amp.T[int(rng.integers(len(amp.T)))]
                n = amp.section((amp.tket(j, 1)[0] if abs(a0[33] + S / 2) < 1 else al.vec(j)) - a0)
                for _ in range(tries):
                    m = n.copy()
                    m[al.ns:] += rng.integers(-2, 3, nk)
                    path += self.step(a0, m) != self.step(a0, n)
        return int(bad), int(path)

    # ------------------------------------------------------------ twist field in picture 0
    def zero(self, i):
        """T_F on the picture -1 ket of twist field i: [(momentum, phase, weight, excited direction or None)]."""
        amp, al = self.amp, self.al
        b, out, seen = al.vec(i), [], set()
        for v, k, t in amp.pco:
            g = al.e(v)
            key = tuple(np.round(g).astype(int))
            if key in seen:
                continue
            o = v - g
            o2 = al.ip(o, o, al.metr)
            x = al.ip(g, b, al.metr) - o2 / 2
            if min(abs(x), abs(x + 0.5)) > 1e-6:
                assert x > 0.4, x
                continue
            seen.add(key)
            w = (2 if o2 > 1e-6 else 1) * 2**-o2 / 3**0.5
            out.append((b + g, (t + al.c(k, b)) % 1, w, o if x < -0.25 else None))
        return out

    # ------------------------------------------------------------ two twist fields as bosons
    def boson_quartic(self, a, b, x, y, s, t, zero="out"):
        """I for <T_a| E_x(1) E_y(w) |T_b> with the E in picture -1/2 (spins +, -) and the twist fields in pictures
        (0, -1) (zero = "out") or (-1, 0) (zero = "ket"). None if the picture 0 field would be excited."""
        amp, al = self.amp, self.al
        K0 = amp.K0
        tot, num, skipped = mp.mpc(0), 0, 0
        f = (mp.sqrt(2) if amp.moved(x) else 1) * (1 / mp.sqrt(2) if amp.moved(y) else mp.mpf(1) / 2)
        pairs = [(pa, (al.vec(b), Fr(0), 1.0, None)) for pa in self.zero(a)] if zero == "out" else [((al.vec(a), Fr(0), 1.0, None), pb) for pb in self.zero(b)]
        for (am, aph, aw, aex), (ket, kph, kw, kex) in pairs:
            end = K0 - am
            for (n1, v1, w1), (n2, v2, w2) in itertools.product(amp.terms(x, -0.5, 1, False), amp.terms(y, -0.5, -1, False)):
                g1, g2 = al.e(v1), al.e(v2)
                if np.abs(ket + g1 + g2 - end).max() > 1e-6:
                    continue
                if aex is not None or kex is not None:
                    skipped += 1
                    continue
                o1, o2 = v1 - g1, v2 - g2
                m = sum(al.ip(o, o, mt) for o in (o1, o2) for mt in (al.metl, al.metr))
                x_ = (*(z + 1 for z in amp.pair(2 * g2, ket, o2, o2)), *amp.pair(v1, v2), *amp.pair(v1, v2 @ al.N))
                c = e1(self.kappa(am) + aph + kph + al.c(n1 + n2, ket) + Fr(al.eps(n1, n2), 2))
                tot += f * aw * kw * w1 * w2 * c * mp.mpf(2) ** (-mp.mpf(rat(m).numerator) / rat(m).denominator) * 4 * amp.i2(x_, s, t)
                num += 1
        return (None if skipped else tot), num


class Four(FourTwist):
    """Four twist fields A, B (picture -1/2, spins +, -), C (picture 0), D (picture -1) with every phase fixed:
    the value of `integral` uses the channel C D only (bosonic intermediate states), out states A and C."""

    def __init__(self, form, ids, cut=14.0):
        super().__init__(form.amp, ids, cut)
        self.form, self.done = form, {}

    def channel(self, order):
        if order not in self.done:
            self.done[order] = self.blocks(order)
        return self.done[order]

    def blocks(self, order):
        al, (a, b, c, d) = self.al, (self.kets[i] for i in order)
        K0 = self.amp.K0
        base = self.amp.section(c[0] + d[0])
        rows = self.kernel(base)
        p = rows @ al.b
        o = (p - p @ al.N) / 2
        m = al.coef(K0) - rows
        f = self.phases(rows, b[0]) + self.phases(m, d[0]) + ((m @ al.M % 2) * rows).sum(1) % 2 / 2
        f = f + float(self.form.kappa(a[0]) + a[1] + b[1] + self.form.kappa(c[0]) + c[1] + d[1])
        ph = np.exp(2j * np.pi * f)
        if self.exc is not None:
            ph = ph * (o @ al.metr @ self.exc) / S**2
        l2, r2 = ((np.einsum("ni,ij,nj->n", o, mt, o) / 2 / S**2) for mt in (al.metl, al.metr))
        key = np.round(np.stack([l2, r2], 1) * 72).astype(np.int64)
        u, inv = np.unique(key, axis=0, return_inverse=True)
        tot = np.bincount(inv.ravel(), ph.real) + 1j * np.bincount(inv.ravel(), ph.imag)
        lev = {(x / 72, y / 72): f for (x, y), f in zip(u.tolist(), tot, strict=True) if abs(f) > 1e-7}
        assert np.abs(b[0] + al.e(rows[0] @ al.b) - (K0 - a[0])).max() < 1e-6
        ex = [al.ip(c[0], d[0], al.metl), al.ip(c[0], d[0], al.metr), al.ip(b[0], c[0], al.metl), al.ip(b[0], c[0], al.metr)]
        return ex, lev, len(rows)

    def integral(self, nr=60, nt=96):
        """(int d^2x F, mismatch of the channels, phases of the two fermionic channels relative to the bosonic one)."""
        tot, err = super().integral(nr, nt)
        return tot, err


def crossing(four):
    """Constant ratios (channel C D) / (channel B C) and / (channel A C) at three points each."""
    ch = [four.channel(o) for o in ("abcd", "adcb", "dbca")]
    if not ch[0][1]:
        return None
    z = np.array([0.5 + 0.2j, 0.5 - 0.6j, 0.5 + 0.7j])
    w = np.exp(1j * np.array([1.2, -1.5, 2.4]))
    return four.value(ch[0], z) / four.value(ch[1], 1 - z), four.value(ch[0], w) / four.value(ch[2], 1 / w)
