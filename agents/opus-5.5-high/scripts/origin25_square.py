# ruff: noqa: E501, E741
r"""D = 8, turns by 1/4 and 1/6: the sectors that do not generate the group, for the shifts left by origin25_scan.py  (task origin-25).

In sector k the states on a right tachyon level obey g^k = 1.  The phase of g is known up to one constant for all the momenta that differ by a vector of C kept by tau, and it is
v.w - (r_1 + oscillators)/n for the right side, + the angle for each left oscillator.  With gcd(k, N) = s there are s possible values of g; if one class takes all of them, one state has g = 1:
a tachyon that nothing removes.  An orbit of s momenta under tau also gives all of them.
Run: python FILE kind IN.pkl OUT.pkl
"""
import pickle
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from math import gcd

import numpy as np
from origin25_frames import FAM, lefts
from origin25_shifts import Family, right_levels


def oscillators(F, k, top):
    """{(energy, g phase): number} of the left oscillators of sector k with fractional modes, energy <= top."""
    out = Counter({(Fr(0), Fr(0)): 1})
    ang = [Fr(a, F.ord) for a in range(F.ord) for _ in range(F.mult[a])] + [Fr(x) for x in F.extra]
    for al in ang:
        t = k * al % 1
        if t == 0:
            t = Fr(1)
        new = Counter()
        for (e, p), z in out.items():
            i = 0
            while e + i * t <= top:
                new[e + i * t, (p + i * al) % 1] += z
                i += 1
        out = new
    return out


def sector(F, k, v):
    """(state of sector k at a tachyon level: none / forced / open, details)."""
    n, N = F.n, F.N
    s = gcd(k, N)
    lev = right_levels(k, n)
    E0, C, beta, _, _ = F.sector(k)
    top = max(lev) - E0
    if top < 0:
        return "none", {}
    w = C(k * v + beta, 2 * float(top))
    if not len(w):
        return "none", {}
    e = float(E0) + (w * w).sum(1) / 2
    osc = oscillators(F, k, top)
    I = F.I
    G = np.linalg.solve(I @ I.T, I)                                     # dual basis of I
    seen, any_, vx = defaultdict(set), False, w @ v
    for i, x in enumerate(w):
        y, length = x @ F.T, 1
        while np.abs(y - x).max() > 1e-6:
            y, length = y @ F.T, length + 1
        for (o, p), _z in osc.items():
            for l, rs in lev.items():
                if abs(e[i] + float(o) - float(l)) > 1e-6:
                    continue
                any_ = True
                if n == 6 and k == 2 and F.sector(2)[4] > 1.5:                    # several ground states: g acts on their finite Heisenberg group by x -> 1/x, so it is not a number and takes both signs
                    return "forced", {}
                if length > 1:
                    if length == s:
                        return "forced", {"moved": True}
                    continue
                d = x - k * v - beta
                # class of d modulo I:  products with a dual basis when d lies in the span of I (always), modulo 1
                c = tuple(np.round((G @ d) % 1, 4) % 1)
                for r1, j in rs:
                    f = (vx[i] + float(p) - float(r1 + j) / n) % 1
                    seen[c].add(round(f * N * 4) % (4 * N))
                if len(seen[c]) == s:
                    return "forced", {}
    if not any_:
        return "none", {}
    for c, f in seen.items():
        f = sorted(f)
        assert all((s * (a - f[0])) % (4 * N) == 0 for a in f), (k, f)
        if len(f) == s:
            return "forced", {}
    return "open", {c: sorted(f) for c, f in seen.items()}


def h_units(F, v):
    """Sector of h: momenta with w_R = 0 and w^2 = 1:  number and phases."""
    w = F.sector(F.n)[1](F.n * v + F.sector(F.n)[2], 1.)
    return int(no_right(F, w - F.n * v).sum())


def no_right(F, d):
    """Sector of h: momenta w = n v + d with w_R = 0.  g^n has the phase w.phi^(n/2) w/2 on II_(18,2), phi^(n/2) = -1 on the right plane: for a vector (c, p) it is (c.tau^(n/2) c + p^2)/2,
    p^2 = c^2 mod 2.  This is b.c with b in the left space, so w_R = 0 when d - b is in C."""
    if not len(d):
        return np.zeros(0, bool)
    D = F.L.dual
    if F.n % 2:                                                        # phi^n = 1 without a sign
        x = d @ D.T
        return np.abs(x - np.round(x)).max(1) < 1e-6
    b = np.einsum("ij,ij->i", D, D @ F.pw[F.n // 2] + D) / 2 @ F.L.C
    x = (d - b) @ D.T
    return np.abs(x - np.round(x)).max(1) < 1e-6


if __name__ == "__main__":
    kind, out = sys.argv[1], []
    data = pickle.load(open(sys.argv[2], "rb"))
    n = FAM[kind][1]
    N = 2 * n
    ks = [k for k in range(2, n) if gcd(k, N) > 1]
    fam = {(L.name, L.label()): L for L in lefts(FAM[kind][0])}
    for o in data:
        if not o[9]:
            continue
        F = Family(fam[o[1], o[2]], o[5], n, (Fr(1, 4), Fr(3, 4)) if kind == "quarter2" else ())
        res = Counter()
        for v in o[9]:
            st = ()
            for k in ks:                                                # stops at the first sector with a tachyon that nothing removes
                st += (sector(F, k, v)[0],)
                if st[-1] == "forced":
                    break
            res[st] += 1
            if "forced" not in st:
                out.append((kind, o[1], o[2], F.ord, F.mult, o[5], v, st, h_units(F, v)))
        print(o[1], "|", o[2], "order", F.ord, "angles", F.mult, "| shifts", len(o[9]), "| sectors", ks, dict(res), flush=True)
    pickle.dump(out, open(sys.argv[3], "wb"))
    print("not decided by these sectors:", len(out), Counter((x[1], x[2], x[7], x[8]) for x in out))
