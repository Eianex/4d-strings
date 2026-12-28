# ruff: noqa: E501, E741
r"""For which right actions of h can a massless scalar be odd, so that the two halves talk to each other?  (task nosusy-class)

Right side only, so it holds for every left lattice, left turn of h, exchange of left factors, or reduction of the rank.  Sector g = (phi_1, phi_2, phi_3) in turns, modulo 2 (phi_i -> phi_i + 1 multiplies by (-1)^F).
Scalars of the sector: r in Z^3 with odd sum, energy sum (r + phi)^2 / 2 - 1/2 plus oscillators.  They are massless on the right when the energy is zero; negative energy = a tachyon unless the left side forbids it.
theta = the order-3 turn, h any commuting diagonal element with angles in multiples of 1/12.  Supersymmetry: a sign vector s with s.phi / 2 an integer for theta and h.
Run: python FILE [theta as 1/3,1/3,1/3]
"""
import itertools
import sys
from collections import defaultdict
from fractions import Fraction as Fr
from functools import lru_cache

HALF = Fr(1, 2)


@lru_cache(None)
def energies(phi, top=Fr(0)):
    """Energies <= top of the scalars of the sector (NS, r0 = 0), with oscillators."""
    out = set()
    rng = [range(-3, 3)] * 3
    osc = sorted({x for p in phi for x in ((p % 1), 1 - (p % 1)) if 0 < x < 1})
    zero = HALF * 0
    # twist fields of the bosons are included: E = sum (r + phi)^2 / 2 - 1/2 + sum f (1 - f) / 2 - (the same) : see below
    for r in itertools.product(*rng):
        if sum(r) % 2 == 0:
            continue
        e = sum((x + p)**2 for x, p in zip(r, phi, strict=True)) / 2 - HALF + sum((p % 1) * (1 - p % 1) for p in phi) / 2
        todo = [e]
        while todo:
            x = todo.pop()
            if x <= top and x not in out:
                out.add(x)
                todo += [x + o for o in osc]
    # vacuum of untwisted planes: one unit oscillator would only raise the energy above zero unless e <= -1, never the case
    return frozenset(out) if out else frozenset({zero} - {zero})


def norm(phi):
    return tuple(x % 2 for x in phi)


def group(gens):
    todo, seen = [norm((Fr(0),) * 3)], {}
    seen[todo[0]] = True
    while todo:
        x = todo.pop()
        for g in gens:
            y = canon(norm(tuple(a + b for a, b in zip(x, g, strict=True))))
            if y not in seen:
                seen[y] = True
                todo.append(y)
    return list(seen)


def canon(phi):
    """phi modulo integer vectors of even sum: the same element of Spin(6)."""
    f = [x % 1 for x in phi]
    odd = int(sum(phi) - sum(f)) % 2
    return (f[0] + odd, f[1], f[2])


def susy(gens):
    return [s for s in itertools.product((1, -1), repeat=3) if all((sum(a * b for a, b in zip(s, g, strict=True)) / 2).denominator == 1 for g in gens)]


def study(theta, n=12):
    T = {canon(norm(tuple(k * x for x in theta))) for k in range(24)}
    out = defaultdict(list)
    for a in itertools.product(range(n), repeat=3):
        for f in (0, 1):
            h = canon((Fr(a[0], n) + f, Fr(a[1], n), Fr(a[2], n)))
            if h in T or susy([theta, h]):
                continue
            G = [g for g in group([theta, h]) if g not in T]
            low = min(min(energies(g), default=Fr(1)) for g in G)
            zero = [g for g in G if Fr(0) in energies(g)]
            even_low = min(min(energies(g), default=Fr(1)) for g in T)
            out[low >= 0 and even_low >= 0, bool(zero)].append((len(G) // len(T) + 1, h, low, sum(bool(susy([g])) for g in zero), len(zero)))
    return out


def half_turn_in_e6():
    """An element h of W(E6) that commutes with theta (fixed-point free of order 3), h = -1 on four directions: determinants, copies, action on the three copies of the theta sector."""
    import numpy as np
    s = np.eye(6, dtype=int)
    C = 2 * s
    for a, b in ((0, 1), (1, 2), (2, 3), (3, 4), (2, 5)):
        C[a, b] = C[b, a] = -1
    R = [np.array(x) for x in itertools.product(range(-3, 4), repeat=6) if np.array(x) @ C @ np.array(x) == 2]   # roots in the simple basis
    S = {tuple(r): s - np.outer(r, r @ C) for r in R}                    # reflections acting on column vectors
    lab = [tuple(r) for r in R]

    def orth(x, y):
        return np.array(x) @ C @ np.array(y)
    # theta = Coxeter elements of three orthogonal A2
    pairs, used = [], []
    for a in lab:
        if any(orth(a, z) for z in used):
            continue
        b = next((b for b in lab if orth(a, b) == -1 and not any(orth(b, z) for z in used)), None)
        if b:
            pairs.append((a, b))
            used += [a, b]
    th = s
    for a, b in pairs:
        th = th @ S[a] @ S[b]
    assert len(pairs) == 3 and (np.linalg.matrix_power(th, 3) == s).all() and round(np.linalg.det(s - th)) == 27
    # h = product of four orthogonal reflections (= -1 on a D4) that commutes with theta; the D4 is spanned by a, theta a, b, theta b
    for a, b in itertools.product(lab, lab):
        ta, tb = tuple(th @ a), tuple(th @ b)
        P = np.array([a, ta, b, tb]).T.astype(float)
        if np.linalg.matrix_rank(P) < 4:
            continue
        h = s - 2 * P @ np.linalg.solve(P.T @ C @ P, P.T @ C)
        if np.abs(h - np.round(h)).max() < 1e-9:
            h = np.round(h).astype(int)
            break
    else:
        return None
    d = round(np.linalg.det(s - h @ th)), round(np.linalg.det(s - th))
    # E6 / (1 - theta) E6: the commutator form <x, (1 - theta)^-1 y> mod 1 has a radical of order 3 (E6*/E6); h on the quotient F3^2
    F = C @ np.linalg.inv(s - th)
    F = np.round(3 * (F - F.T)).astype(int) % 3
    rad = [x for x in itertools.product(range(3), repeat=6) if not (F @ x % 3).any()]
    minus = all((((h + s) @ x) @ F % 3 == 0).all() for x in s)
    return {"commute": bool((h @ th == th @ h).all()), "h^2 = 1": bool((h @ h == s).all()), "trace h": int(np.trace(h)), "det(1 - h theta)": d[0], "det(1 - theta)": d[1], "form rank over F3": 6 - round(np.log(len(rad)) / np.log(3)), "h = -1 on the quotient": minus}


if __name__ == "__main__":
    th = tuple(Fr(x) for x in (sys.argv[1] if len(sys.argv) > 1 else "1/3,1/3,1/3").split(","))
    # theta with an even lift that keeps supersymmetry
    th = next(t for t in ((th[0] + k, th[1], th[2]) for k in (0, 1)) if susy([t]))
    print("theta", *th, "susy", susy([th]), "energies", sorted(energies(canon(th), Fr(1, 2))))
    z = canon((Fr(1), Fr(0), Fr(0)))
    print("(-1)^F theta:", sorted(energies(canon(tuple(a + b for a, b in zip(th, z, strict=True))), Fr(1, 2))), " (-1)^F:", sorted(energies(z, Fr(1, 2))))
    print("half turn of two planes inside W(E6):", half_turn_in_e6())
    o = study(th)
    for k in sorted(o):
        v = o[k]
        print("no negative right energy:", k[0], "| massless odd scalars possible:", k[1], "| h:", len(v))
        for m, h, low, s, n in sorted(v, key=lambda x: (x[0], x[1]))[:14]:
            print("    order of the extension", m, "h = (" + ", ".join(map(str, h)) + ")", "lowest odd energy", low if low < 1 else "> 0", "sectors with zeros", n, "of them supersymmetric", s)
