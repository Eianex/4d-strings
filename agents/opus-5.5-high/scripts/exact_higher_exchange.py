# ruff: noqa: E501
r"""Exchange-residue control of the four-twist sewing (task exact-higher, control (d) of twist-phase).

Amplitude psi_i psibar_i phi_j phibar_j; the residue R of the massless pole where phibar_j and phi_j (or psi_i and psibar_i) meet
must be c Q_i.Q_j with one constant c for untwisted (E) and twisted (T) fields. Conjugate states, the same rule for E and T:
  conjugate boson  = ket |K0 - a> with the phase that makes its two-point function with |a> equal to +1,
  conjugate fermion = Qbar (the supercharge of the other chirality) acting from the left on it,
  conjugate boson in picture 0 = its k.psi part: the lattice operator (lambda_1 = -1, ghost +1) from the left.
E fields: product of cocycles and Gamma functions (as higher_couplings_exchange.py, without its free sign).
T fields: twist_phase.Four.blocks, unchanged; R is the coefficient of |x|^-2 of the sewn channel:
  x^(cd - nl/8) (1-x)^(bc - nl/8) theta3^-nl sum_P f_P q^(o_P^2/2),  q = x/16 (1 + x/2 + ...), so the left level-one coefficient
  of a term with odd norm 2 l is 16^-l (l/2 - bc); the N-even Cartan currents are the term l = 0 (-b.c), the N-odd roots l = 1.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE FIELDS.pkl OUT.json [pairs]
"""

import itertools
import json
import pickle
import sys
from collections import defaultdict
from fractions import Fraction as Fr

import higher_couplings_amplitude as h
import mpmath as mp
import numpy as np
import twist_phase as tp
from higher_couplings_algebra import DIM, S


def operators(al):
    qb, vp = np.zeros(DIM), np.zeros(DIM)
    qb[28], qb[29], qb[30:33], qb[33] = S / 2, -S / 2, -S / 2, S / 2
    vp[28], vp[33] = -S, S
    return (qb, al.coef(qb)), (vp, al.coef(vp))


# ---------------------------------------------------------------- untwisted pairs
def estates(A, i):
    """chiral boson, chiral fermion, conjugate fermion, conjugate boson in picture 0: lists (coefficients, vector, weight)."""
    al = A.al
    (qb, kqb), (vp, kvp) = operators(al)
    bos = A.terms(i, -1, 0, True)
    fer = A.terms(i, -0.5, 1, True)
    k, v, _ = bos[0]
    vb = A.K0 - v
    kb = al.coef(vb)
    con = [(kb, vb, 1.0)]
    if A.moved(i):
        r = 0.5**0.5
        con = [(kb, vb, r), (al.coef(vb @ al.N), vb @ al.N, r * complex(h.e1(al.eta(kb))))]
    two = sum(complex(w1) * complex(w2) * (-1) ** al.eps(k1, k2) for (k1, v1, w1), (k2, v2, w2) in itertools.product(con, bos)
              if np.abs(v1 + v2 - A.K0).max() < 1e-6)
    assert abs(abs(two) - 1) < 1e-9, two
    con = [(k1, v1, w1 / two) for k1, v1, w1 in con]
    cfer = [(k1 + kqb, v1 + qb, w1 * (-1) ** al.eps(kqb, k1)) for k1, v1, w1 in con]
    czero = [(k1 + kvp, v1 + vp, w1 * (-1) ** al.eps(kvp, k1)) for k1, v1, w1 in con]
    return bos, fer, cfer, czero


def eresidues(A, i, j):
    """Residues (vector, fermion, gaugino) of <phibar_j(oo) phi_j(1) psi_i(x) psibar_i(0)>."""
    al = A.al
    _, fi, cfi, _ = estates(A, i)
    bj, _, _, czj = estates(A, j)
    acc = defaultdict(complex)
    for u in itertools.product(czj, bj, fi, cfi):
        if np.abs(sum(z[1] for z in u) - A.K0).max() > 1e-6:
            continue
        n = [z[0] for z in u]
        ph = al.eps(n[0], n[1]) + al.eps(n[0] + n[1], n[2]) + al.eps(n[0] + n[1] + n[2], n[3])
        acc[(*A.pair(u[2][1], u[3][1]), *A.pair(u[1][1], u[2][1]))] += complex(u[0][2]) * complex(u[1][2]) * complex(u[2][2]) * complex(u[3][2]) * (-1) ** ph
    e = mp.mpf("1e-9")

    def total(s, t):
        return sum(w * A._i0(k, s, t) for k, w in acc.items() if abs(w) > 1e-12)

    dirs = [(1, 1), (1, -3), (2, 1)]
    m = mp.matrix([[1 / mp.mpf(s), 1 / mp.mpf(u), 1 / mp.mpf(-s - u)] for s, u in dirs])
    y = mp.matrix([total(e * s, e * u) * e / mp.pi for s, u in dirs])
    return [complex(z) for z in mp.lu_solve(m, y)]


# ---------------------------------------------------------------- twisted pairs
class Pole(tp.Four):
    def __init__(self, form, kets, cut=10.0):
        self.amp, self.al, self.cut = form.amp, form.amp.al, cut
        self.form, self.done = form, {}
        self.kets, self.exc, self.ok, self.weight = kets, None, True, 1.0

    def residue(self, order="abcd"):
        """(coefficient of x^-1 xbar^-1 from the N-even Cartan currents, from N-odd roots, other level-one pieces, most singular exponents)."""
        (cd, cdb, bc, bcb), lev, _ = self.channel(order)
        nl, nr = self.al.nodd
        a, ab = cd - nl / 8, cdb - nr / 8
        cartan, roots, other, lead = 0j, 0j, 0j, []
        for (l2, r2), f in lev.items():
            lead.append((round(a + l2, 4), round(ab + r2, 4)))
            for k, kb in itertools.product((0, 1), (0, 1)):
                if abs(a + l2 + k + 1) > 1e-6 or abs(ab + r2 + kb + 1) > 1e-6:
                    continue
                c = f * 16.0 ** (-l2 - r2) * ((l2 / 2 - bc) if k else 1) * ((r2 / 2 - bcb) if kb else 1)
                if (l2, r2, k, kb) == (0, 0, 1, 0):
                    cartan += c
                elif abs(l2 - 1) < 1e-9 and (r2, k, kb) == (0, 0, 0):
                    roots += c
                else:
                    other += c
        return cartan, roots, other, sorted(set(lead))[:3]


def tkets(form, i):
    """Kets (momentum, phase) of twist field i: phi, psi, psibar, phibar in picture 0; and kappa(a) - kappa(K0 - a)."""
    amp, al = form.amp, form.amp.al
    (qb, kqb), (vp, kvp) = operators(al)
    v = al.vec(i)
    vb = amp.K0 - v
    pb = -form.kappa(vb)
    return {"phi": (v, Fr(0)), "psi": amp.tket(i, 1), "psibar": (vb + qb, (pb + al.c(kqb, vb)) % 1),
            "phibar0": (vb + vp, (pb + al.c(kvp, vb)) % 1)}, (form.kappa(v) - form.kappa(vb)) % 1


def tresidues(form, i, j):
    """Residue with the boson pair sewn, with the fermion pair sewn, and their pieces."""
    ki, sym = tkets(form, i)
    kj, _ = tkets(form, j)
    one = Pole(form, {"a": ki["psi"], "b": ki["psibar"], "c": kj["phibar0"], "d": kj["phi"]}).residue()
    two = Pole(form, {"a": kj["phibar0"], "b": kj["phi"], "c": ki["psi"], "d": ki["psibar"]}).residue()
    return one, two, sym


def main(path, out, n=30):
    mp.mp.dps = 40
    n = int(n)
    d = pickle.load(open(path, "rb"))
    A = h.Amplitude(d)
    al = A.al
    (qb, kqb), (vp, kvp) = operators(al)
    assert al.eta(kqb) == 0 and al.eta(kvp) == 0 and np.abs(qb @ al.N - qb).max() < 1e-9
    rng = np.random.default_rng(7)
    ev = [i for i, t in enumerate(al.tw) if not t]
    res = {"E pairs": [], "T pairs": [], "T pairs with rho + 1/2": []}
    pairs = [(i, i) for i in ev[: n // 3]] + [tuple(int(x) for x in rng.choice(ev, 2, replace=False)) for _ in range(4 * n)]
    for i, j in pairs:
        q = al.ip(al.e(al.vec(i)), al.e(al.vec(j)), al.metl)
        if abs(q) < 1e-9 or len(res["E pairs"]) >= n:
            continue
        r = eresidues(A, i, j)
        res["E pairs"].append([i, j, q, r[0].real, r[0].imag, r[1].real, r[2].real])
        print("E", i, j, "Q.Q", round(q, 6), "R", np.round(r[0], 8), "R / Q.Q", np.round(r[0] / q, 8), "fermion, gaugino", np.round(r[1].real, 6), np.round(r[2].real, 6), flush=True)
    for key, rho in (("T pairs", Fr(0)), ("T pairs with rho + 1/2", Fr(1, 2))):
        form = tp.Form(A, rho)
        T = A.T
        pairs = [(i, i) for i in T[: n // 2]] + [tuple(int(x) for x in rng.choice(T, 2, replace=False)) for _ in range(n)]
        for i, j in pairs[: n + n // 2] if rho == 0 else pairs[:6]:
            q = al.ip(al.vec(i), al.vec(j), al.metl)
            (c1, r1, o1, lead1), (c2, r2, o2, lead2), sym = tresidues(form, i, j)
            res[key].append([i, j, q, c1.real, c1.imag, r1.real, r1.imag, abs(o1), c2.real, c2.imag, r2.real, r2.imag, abs(o2), float(sym)])
            print(key, i, j, "Q.Q even", round(q, 6), "bosons sewn: Cartan", np.round(c1, 8), "odd roots", np.round(r1, 8), "other", abs(o1),
                  "| fermions sewn:", np.round(c2, 8), np.round(r2, 8), abs(o2), "| kappa(a) - kappa(K0 - a)", sym, "| exponents", lead1[:2], lead2[:2], flush=True)
    json.dump({"note": "Exchange residues. E pairs: [i, j, Q.Q, Re R, Im R, fermion residue, gaugino residue]. T pairs: [i, j, even Q.Q, then for the boson pair sewn and for the fermion pair sewn: "
                       "Re, Im of the Cartan part, Re, Im of the odd-root part, |other|; kappa(a) - kappa(K0 - a)].", **res}, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
