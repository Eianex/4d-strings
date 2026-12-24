"""One integer program over all vev sets of 28:684: D = 0 on the Cartan, a protected top H_u, masses.

Unknowns: y (covector on the 16 commuting charges), on_s for each neutral charge class s, x_s = sum
of |v|^2 >= 0. Conditions, all necessary for a vacuum of the kind asked for:
  D      sum x_s s = -T, x_s <= X on_s;
  y      y.s >= 0 for every s that is on;
  mu     y.(h + l) >= 1 for the chosen H_u h and all l in the sixteen L: no mu term at any order;
  break  a (3bar, 3) field of the two colour halves and a field that ties the weak halves are on;
  top    the matchings of Q and u leave out one Q and one u of the cubic coupling of h;
  mass   for each type a matching of the needed size (after the eaten fields) of pairs with
         y.(a + b) <= 0. Relaxation of "the mass matrix has full rank".
Run: ... python FILE {su5|sm} H_CLASS(155|156|157) [free type ...]    free: types without the mass row
"""

import sys
import time

import det192_28_684_lib as lib
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

NEED = {"Q": ("Q", "Qc", 3), "u": ("u", "uc", 4), "d": ("d", "dc", 10), "L": ("L", "Lc", 11),
        "e": ("e", "ec", 5), "octet": ("octet", "octet", 1), "triplet": ("triplet", "triplet", 3)}
# class of Q and of u in the cubic coupling of each H_u: one member must stay out of the mass
# matching, or the light quarks have no component in the top coupling
TOP = {155: ((1, 3), (8, 10)), 156: ((0, 2), (7, 9)), 157: ((1, 3), (6,)), 158: ((1, 3), (6,))}
TIE = (73, 82, 92, 111)
BOX, XMAX, XMIN, LMAX = 60., 400., .05, 30.


def classes(p, idx):
    """Distinct charges of the pieces idx: [(charge, members)]."""
    out = {}
    for i in idx:
        out.setdefault(tuple(p.iq[i]), []).append(int(i))
    return [(np.array(k) / p.den, v) for k, v in out.items()]


def program(p, h, su5, free=(), limit=600, grow=(), cost_on=None):
    c5 = p.su5()
    s = classes(p, [i for i in p.of("1") if not (su5 and c5[i])])
    ns, d = len(s), p.rank
    S = np.array([x for x, _ in s])
    var = {"y": 0, "on": d, "x": d + ns}
    n = d + 2 * ns
    rows, lo, hi = [], [], []

    def add(c, a, b):
        rows.append(c)
        lo.append(a)
        hi.append(b)
    T = p.it / p.den
    for j in range(d):
        add({var["x"] + i: S[i, j] for i in range(ns) if S[i, j]}, -T[j], -T[j])
    big = [BOX * np.abs(x).sum() for x, _ in s]
    for i in range(ns):
        add({var["x"] + i: 1, var["on"] + i: -XMAX}, -np.inf, 0)
        add({var["x"] + i: 1, var["on"] + i: -XMIN}, 0, np.inf)
        add({**{j: S[i, j] for j in range(d) if S[i, j]}, var["on"] + i: -big[i]}, -big[i], np.inf)
    for g in ((95, 96), TIE):
        add({var["on"] + i: 1 for i in range(ns) if set(s[i][1]) & set(g)}, 1, np.inf)
    ch = p.iq / p.den
    for l in p.of("L"):
        w = ch[h] + ch[l]
        add({j: w[j] for j in range(d) if w[j]}, 1, np.inf)
    ints = [var["on"] + i for i in range(ns)]
    for t, (a, b, need) in NEED.items():
        if t in free:
            continue
        ra, rb = classes(p, p.of(a)), classes(p, p.of(b))
        same = a == b
        at = {}
        for i, (wa, ma) in enumerate(ra):
            for j, (wb, mb) in enumerate(rb):
                if same and j < i:
                    continue
                if t == "L" and (h in mb and len(mb) == 1):
                    continue
                w = wa + wb
                m = BOX * np.abs(w).sum()
                # z = number of matched pairs of this class, o = allowed
                o, z = n, n + 1
                n += 2
                ints.append(o)
                top = min(len(ma), len(mb))
                add({**{q: w[q] for q in range(d) if w[q]}, o: m}, -np.inf, m)
                add({z: 1, o: -top}, -np.inf, 0)
                at[i, j] = z
        for i, (_, ma) in enumerate(ra):
            cut = t in "Qu" and bool(set(ma) & set(TOP[h][t == "u"]))
            add({z: 1 + (same and k[0] == k[1]) for k, z in at.items() if i in (
                k if same else k[:1])}, 0, len(ma) - cut)
        if not same:
            for j, (_, mb) in enumerate(rb):
                add({z: 1 for k, z in at.items() if k[1] == j}, 0,
                    len(mb) - (t == "L" and h in mb))
            add({z: 1 for z in at.values()}, need, np.inf)
        else:
            add({z: 2 for z in at.values()}, need, np.inf)
    for bad in grow:                                  # subsets of `bad` fail: something else is on
        add({var["on"] + i: 1 for i in range(ns) if i not in bad}, 1, np.inf)
    m = lil_matrix((len(rows), n))
    for i, r in enumerate(rows):
        for j, z in r.items():
            m[i, j] = z
    integ, low, up = np.zeros(n), np.zeros(n), np.full(n, 40.)
    integ[ints] = 1
    low[:d], up[:d] = -BOX, BOX
    up[ints] = 1
    up[var["x"]:var["x"] + ns] = XMAX
    cost = np.zeros(n)
    if cost_on is not None:
        cost[var["on"]:var["on"] + ns] = cost_on
    r = milp(cost, integrality=integ, bounds=Bounds(low, up),
             constraints=[LinearConstraint(m.tocsr(), lo, hi)], options={"time_limit": limit})
    if r.x is None:
        return r, None, None, s
    on = [i for i in range(ns) if r.x[var["on"] + i] > .5]
    return r, on, r.x[:d], s


if __name__ == "__main__":
    f, _, _ = lib.load()
    p = lib.Pieces(f)
    t0 = time.time()
    r, on, y, s = program(p, int(sys.argv[2]), sys.argv[1] == "su5", sys.argv[3:], limit=80)
    print(sys.argv[1:], "status", r.status, r.message, f"{time.time() - t0:.0f} s")
    if on is not None:
        print("  on:", len(on), "of", len(s), [s[i][1] for i in on])
        print("  y:", np.round(y, 3).tolist())
