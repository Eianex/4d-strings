# ruff: noqa: E501
r"""Half turn of one right plane with the flip of one left A2 block in content 28 (task a2cubed-28-z4r).

Own derivation on the covariant lattice Lam of higher-couplings @ 9ca977b1 (rank 34, cocycles, lift of N); no phase
formula of plane_exchange_action.py is used. An automorphism of the model is V_P -> e(xi(P)) V_(F P) with
  F Lam = Lam,  F N = N F,  xi(P + Q) = xi(P) + xi(Q) + [eps(P, Q) - eps(F P, F Q)] / 2,
  g N = N g on operators,  T_F, the flat fermions and the character of the twisted ground state fixed.
xi is solved exactly mod 1. The solution with F = 1 gives the whole diagonal label group (Smith form).
Then the action on the 263 fields, the phase of W, and lambda(g m) = phase lambda(m) on every stored coefficient.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:HC python FILE F28.pkl HC OUT.json
HC = directory with higher_couplings_*.py and hc_28.json, hc_28_five.json (from higher-couplings @ 9ca977b1), F28.pkl =
output of `higher_couplings_run.py fields 28`.
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
from higher_couplings_algebra import DIM, S, solve_mod1
from higher_couplings_amplitude import Amplitude


class Lift:
    """Automorphism of the vertex algebra over the matrix F (row vectors, P -> P F); extra = further rows."""

    def __init__(self, amp, F):
        self.amp, al, self.F = amp, amp.al, F
        self.al = al
        self.FF = f = al.coef_rows(al.b @ F)
        self.B = (f @ al.M @ f.T + al.M) % 2
        assert (self.B == self.B.T).all()
        one = np.eye(al.rank, dtype=np.int64)
        rows, rhs = [], []
        for i in range(al.rank):                              # g N = N g: xi(NP) + eta(P) = eta(FP) + xi(P)
            rows.append(al.NN[i] - one[i])
            rhs.append(al.eta(f[i]) - al.eta(one[i]) - self.quad(al.NN[i]))
        for v, k, ph in amp.pco:                              # T_F fixed, phases included
            w = next(p for x, _, p in amp.pco if np.abs(x - v @ F).max() < 1e-6)
            rows.append(k)
            rhs.append(w - ph - self.quad(k))
        for j, sg in itertools.product((28, 29), (S, -S)):    # flat fermions fixed
            v = np.zeros(DIM)
            v[j], v[33] = sg, -S
            rows.append(al.coef(v))
            rhs.append(-self.quad(rows[-1]))
        for i in range(al.ns, al.rank):                       # c_k |B0> = chi(k) |B0> is preserved
            k = one[i]
            a, kk = al.split(k @ f)
            assert not (k @ f)[: al.ns].any()
            rows.append(k)
            rhs.append(sum((int(x) * y for x, y in zip(kk, al.chi, strict=True)), Fr(0)) * -1 - al.kq(kk) + al.chi[i - al.ns] - a)
        self.rows, self.rhs = rows, [x % 1 for x in rhs]
        self.h, self.free = solve_mod1(self.rows, self.rhs)

    def quad(self, k):
        b = self.B
        q = sum(int(k[i] * k[j] * b[i, j]) for i in range(len(k)) for j in range(i))
        q += sum(int(k[i] * (k[i] - 1) // 2 * b[i, i]) for i in range(len(k)))
        return Fr(q % 2, 2)

    def xi(self, k):
        return (sum((int(a) * x for a, x in zip(k, self.h, strict=True) if a), Fr(0)) + self.quad(k)) % 1

    def fields(self):
        """image[i], phase[i]: g phi_i = e(phase) phi_image, picture -1; phase of the supercharge; of W."""
        al, amp = self.al, self.amp
        key = {}
        for i, t in enumerate(al.tw):
            if not t:
                key[tuple(al.coef(al.vec(i)))] = i, Fr(0)
                key.setdefault(tuple(al.coef(al.vec(i)) @ al.NN), (i, al.eta(al.coef(al.vec(i)))))
        img, ph = {}, {}
        for i, t in enumerate(al.tw):
            if t:
                continue
            k = al.coef(al.vec(i))
            j, e = key[tuple(k @ self.FF)]                    # V_(FP) = e(-e) x (partner term of field j)
            img[i], ph[i] = j, (self.xi(k) - e) % 1
        # twisted fields: g |B> = e(xi(s)) c_(F s) |B0> e(phi0), |B> = c_s |B0>; F s has the same N-even part
        qp, qm = (amp.Q[s][1] for s in (1, -1))
        dq = self.xi(qp), self.xi(qm)
        assert dq[0] == dq[1], "supercharge phases"
        ket = {i: amp.tket(i, -1)[0] for i in amp.T}
        rel = {}
        for i in amp.T:                                      # ket basis: state |ket> = c_s |B0>
            s = al.sect(ket[i])
            a, kk = al.split(s @ self.FF)
            rel[i] = (self.xi(s) + a + sum((int(x) * y for x, y in zip(kk, al.chi, strict=True)), Fr(0)) + al.kq(kk)) % 1
        # two-point function <T_a| V_n |T_b> fixes 2 phi0
        val = set()
        for a, b in itertools.product(amp.T, repeat=2):
            n = amp.section(amp.K0 - amp.tket(a, 1)[0] - ket[b])
            s2 = n @ self.FF                                 # same amplitude with n replaced by F n
            d = self.xi(n) + al.c(s2, ket[b]) - al.c(n, ket[b])
            # the out state <T_a| is c built on tket(a, +1) = Q_+ Q_-^-1 |tket(a, -1)>: phase rel[a] + 2 phi0 parts equal
            val.add((-d - rel[a] - rel[b]) % 1)
        assert len(val) == 1, ("twisted two-point function", val)
        self.phi2 = val.pop()
        for i in amp.T:                                      # remove the supercharge phase: picture -1
            img[i], ph[i] = i, (rel[i] + self.phi2 / 2 - dq[0]) % 1
        self.w = (-2 * dq[0]) % 1
        n = len(al.tw)
        return [img[i] for i in range(n)], [ph[i] for i in range(n)], self.w


def setup(path):
    amp = Amplitude(path)
    al = amp.al
    al.coef_rows = lambda x: np.array([al.coef(v) for v in x])
    return amp


def flips(amp):
    """All F = product of flips of single left A2 blocks and of single right planes contained in N, that keep Lam."""
    al = amp.al
    left = [i for i in range(11) if np.abs(al.N[2 * i: 2 * i + 2, 2 * i: 2 * i + 2] - np.eye(2)).max() > 1e-9
            and np.abs(al.N[2 * i: 2 * i + 2]).sum() == np.abs(al.N[2 * i: 2 * i + 2, 2 * i: 2 * i + 2]).sum()]
    right = [i for i in range(3) if np.abs(al.N[22 + 2 * i: 24 + 2 * i, 22 + 2 * i: 24 + 2 * i] - np.eye(2)).max() > 1e-9]
    out = []
    for r in range(1, len(left) + len(right) + 1):
        for c in itertools.combinations([*left, *(11 + i for i in right)], r):
            F = np.eye(DIM)
            for i in c:
                F[2 * i: 2 * i + 2, 2 * i: 2 * i + 2] = al.N[2 * i: 2 * i + 2, 2 * i: 2 * i + 2]
            if all(al.inside(v) for v in al.b @ F):
                out.append((c, F))
    return left, right, out


def test(img, ph, w, coef, tol):
    """Every stored coefficient, zeros included: lambda(g m) = e(w - sum of phases) lambda(m)."""
    c = Counter()
    bad = []
    for m, (z, err) in coef.items():
        t = tuple(sorted(img[i] for i in m))
        d = float((sum(ph[i] for i in m) - w) % 1)
        if t not in coef:
            c["image not stored"] += 1
            continue
        z2, e2 = coef[t]
        # W(phi) invariant: coefficient of g-transformed monomial
        lim = max(tol, 5 * (err + e2))
        diff = abs(np.exp(2j * np.pi * d) * z2 - z)
        zero = abs(z) <= max(tol, 5 * err)
        if t == m:
            c["diagonal, " + ("allowed" if min(d, 1 - d) < 1e-9 else "forbidden") + (", zero" if zero else ", not zero")] += 1
        else:
            c["exchanged, " + ("zero" if zero else "not zero")] += 1
        if diff > lim:
            bad.append((m, z, z2, d))
    return dict(sorted(c.items())), bad


def coefficients(hc):
    lam = 2.235260532105805
    d = json.load(open(f"{hc}/hc_28.json"))
    five = json.load(open(f"{hc}/hc_28_five.json"))
    c3 = {tuple(m): (z, 0.0) for m, z in d["C3"]}
    c4 = {tuple(m): (0.0 if n is None else s * lam * 2 ** (n / 6), 0.0) for m, s, n in d["lambda"]}
    c5 = {tuple(m): (z, 0.0) for m, z in five["exact, no twist fields"]}
    c52 = {tuple(m): (z, e) for m, z, e in five["two twist fields"] if z is not None}
    return {"cubic": c3, "quartic": c4, "quintic, 0 twist fields": c5, "quintic, 2 twist fields": c52}


def main(path, hc, out):
    amp = setup(path)
    al = amp.al
    left, right, fl = flips(amp)
    print("rank", al.rank, "det", al.det, "left blocks flipped by N:", left, "right planes:", right)
    print("products of single flips that keep the lattice:", [c for c, _ in fl])
    one = Lift(amp, np.eye(DIM))
    print("F = 1: free phases, torsion of the label group", one.free)
    co = coefficients(hc)
    res = {}
    for c, F in fl:
        try:
            g = Lift(amp, F)
            img, ph, w = g.fields()
        except AssertionError as e:
            print(c, "no lift:", e)
            continue
        swaps = sum(i != j for i, j in enumerate(img)) // 2
        print("\nF", c, "free", g.free, "W phase", w, "exchanged pairs", swaps, "2 phi0", g.phi2)
        for name, z in co.items():
            r, bad = test(img, ph, w, z, 2e-5)
            print("  ", name, len(z), r, "VIOLATIONS", len(bad), bad[:3])
        r, bad = test(img, ph, (w + Fr(1, 2)) % 1, co["quartic"], 2e-5)
        print("   control, W -> +W: violations", len(bad))
        ph2 = list(ph)
        ph2[0] = (ph2[0] + Fr(1, 2)) % 1
        print("   control, one field changed: violations", len(test(img, ph2, w, co["quartic"], 2e-5)[1]),
              "cubic", len(test(img, ph2, w, co["cubic"], 2e-5)[1]))
        res[str(c)] = {"image": img, "phase": [str(x) for x in ph], "W": str(w)}
    json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
