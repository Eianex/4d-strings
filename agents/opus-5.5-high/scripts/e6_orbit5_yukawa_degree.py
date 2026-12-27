"""Lowest degree of the Yukawa terms of orbit 5 in any vacuum (R6028).

Independent of the vacuum: the background may be any multiplet that contains a Standard Model
singlet, and the term must (a) add up to the labels of W with n - 3 picture changes (U(1)^4 charges,
right-moving momentum, H-momentum, sector) and (b) contain a singlet of SU(3)^5. Each multiplet is
used whole, so both conditions are necessary for every choice of vevs. (b) matters: without it the
up-type Yukawa seems to start at degree 5. Symmetry of repeated fields is not used; a listed term
may still vanish. Quarks and Higgs doublets are all the massless states with those charges, light
or heavy. Hd is any doublet of charge -1/2, so the lepton term includes L L e.

F-flatness (R6030). `self_couplings(3)` gives the cubic superpotential of the backgrounds: only
P T X and P T' X', with P = (6bar_D,3_E), T, T' = (3bar_D,3bar_E) and octets X, X' of D (T, X in
theta^0; T', X' in theta^3). In indices, P = S_{e,ab} (symmetric in ab), T = w^e_a. The F-terms of
X and T make (P T)_8 = 0 and S_e X symmetric; the same with primes. Every up term of degree 6 or 7
has one P, one T or T', one or two octets, and nothing else charged under D or E (`up_structure`):
* one octet: the only singlet contains (P T)_8 or (P T')_8, both zero;
* two octets: only (P T)_10bar . (X X')_10 = eps^{adc} S_{e,ab} X^b_d w^e_g X'^g_c is left, and it
  is zero because S_e X is symmetric in a, d.
So on a background with vanishing cubic F-terms (both coefficients nonzero) the up Yukawa starts at
degree 8. No quartic term contains P, T, T', X or X', so the corrections to these F-terms are of
degree 4 in the vevs and cannot give back a term below degree 8.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_orbit5_yukawa_degree.py
"""

import itertools
import json
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from functools import cache

import e6_orbit5_flat_vacuum as fl
import e6_orbit5_labels as lab
import e6_orbit_embeddings as em
import numpy as np

MULT = json.loads(lab.OUT.read_text())["multiplets"]
TERMS = {"up": "Q u Hu", "down": "Q d L", "lepton": "L e L", "udd": "u d d",
         "QQQL": "Q Q Q L", "uude": "u u d e", "mu": "Hu L",
         "QQD": "Q Q dc", "ueD": "u e dc"}
LABEL = np.array([[int(fl.DEN * Fr(t)) for k in ("u1", "p_A2", "p_D4", "H") for t in x[k]]
                  + [fl.DEN * x["sector"]] for x in MULT], dtype=np.int64)


def tensor(irreps, p, q):
    """Racah-Speiser product of {(a, b): n} with the irrep (p, q) of SU(3)."""
    out = Counter()
    for (a, b), n in irreps.items():
        for (x, y), m in em.su3_weights(p, q).items():
            k, r, s = a + x + 1, b + y + 1, 1
            while s and (k <= 0 or r <= 0):
                if k == 0 or r == 0:
                    s = 0
                elif k < 0:
                    k, r, s = -k, r + k, -s
                else:
                    k, r, s = k + r, -r, -s
            if s:
                out[k - 1, r - 1] += s * n * m
    return {i: n for i, n in out.items() if n}


@cache
def singlets(term):
    """Number of singlets of SU(3)^5 in a product of multiplets (sorted tuple of indices)."""
    total = 1
    for j in range(0, 10, 2):
        irreps = {(0, 0): 1}
        for m in term:
            irreps = tensor(irreps, *MULT[m]["dynkin"][j:j + 2])
        total *= irreps.get((0, 0), 0)
        if not total:
            break
    return total


@cache
def backgrounds(k):
    """{U(1)^4 charge: [(multiplets, labels)]} of the products of k such multiplets."""
    out = defaultdict(list)
    for c in itertools.combinations_with_replacement(sorted({s["mi"] for s in fl.neutral()}), k):
        t = sum((LABEL[i] for i in c), np.zeros(14, dtype=np.int64))
        out[t[:4].tobytes()].append((c, t[4:]))
    return out


def terms(name, degree, skip=()):
    """(allowed by the labels, [(matter multiplets, background)] that also contain a singlet).
    ``skip``: multiplets that may not be used as matter."""
    words = TERMS[name].split()
    ext = {tuple(sorted(x)) for x in itertools.product(
        *[{s["mi"] for s in fl.pick(w)} - set(skip) for w in words])}
    raw, hit = 0, []
    for e in sorted(ext):
        need = fl.TARGET[7:] - sum(LABEL[i] for i in e)
        for c, t in backgrounds(degree - len(words)).get(need[:4].tobytes(), ()):
            q = need[4:] - t
            if q[9] % (6 * fl.DEN) == 0 and tuple(map(int, q[:9])) in fl.pictures(degree - 3):
                raw += 1
                if singlets(tuple(sorted(e + c))):
                    hit.append((e, c))
    return raw, hit


def self_couplings(n):
    """Terms of degree n of the superpotential made only of background multiplets."""
    out = []
    for group in backgrounds(n).values():
        for c, _ in group:
            need = fl.TARGET[7:] - sum(LABEL[i] for i in c)
            if (not any(need[:4]) and need[13] % (6 * fl.DEN) == 0
                    and tuple(map(int, need[4:13])) in fl.pictures(n - 3) and singlets(c)):
                out.append(c)
    return sorted(out)


def up_structure(degree):
    """Charged content under D and E of the up terms: {(matter), (background)}, by multiplets."""
    def charged(ms):
        return tuple(m for m in ms if any(MULT[m]["dynkin"][6:]))
    return {(charged(e), charged(c)) for e, c in terms("up", degree)[1]}


def main():
    def show(ms):
        return " ".join(f"{MULT[m]['rep'].replace(' ', '')}[{MULT[m]['sector']}]" for m in ms)
    print("Q multiplets:", sorted({s["mi"] for s in fl.pick("Q")}))
    for name, top, skip in (("up", 6, ()), ("up", 8, (34,)), ("down", 3, ()), ("lepton", 4, ()),
                            ("udd", 3, ())):
        print(name, "without matter multiplets" if skip else "", *skip)
        for n in range(3, top + 1):
            raw, hit = terms(name, n, skip)
            print(f"  degree {n}: {raw} allowed by the labels, {len(hit)} with a gauge singlet")
            for e, c in hit[:4]:
                print("      ", show(e), " x ", show(c))
            if hit:
                break
    for n in (3, 4):
        print(f"superpotential of the backgrounds, degree {n}:", *map(show, self_couplings(n)),
              sep="\n   ")
    for n in (6, 7, 8):
        print(f"up terms of degree {n}, charged under D or E:", sorted(up_structure(n)))


if __name__ == "__main__":
    main()
