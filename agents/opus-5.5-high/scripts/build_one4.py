# ruff: noqa: E402, E501, E701, E702, E731, E741
"""build-one4: one step W (-1)^F on the strings 'six over two' of build_six2.py: turn (1,2,3)/6, left E8 + E8 + D4 + A2  (R18263-R18269, R18300-R18309)

The machine is build_nolock.py (branch opus-5.5-high/build-nosusytop) with another left lattice and another right turn.  Folder with build_nolock.py and build_nolock_hand.py in NOLOCK if they are not beside this file.
content              : extra pairs that make the three forces meet at the string without superpartners
doors                : sectors and norms of the left vectors where a tachyon can live
"""
import collections
import itertools
import os
import pathlib
import sys

import numpy as np

sys.path[:0] = [str(pathlib.Path(__file__).resolve().parent), os.environ.get("NOLOCK", ".")]
os.environ.setdefault("C74", str(pathlib.Path(__file__).resolve().parent))
import build_six2 as Z  # brings the turn of build_turn123.py and the line of order two
import build_turn123 as TT

C, L = collections.Counter, Z.L


def rights():
    """as rights() of build_ten.py for the turn (1,2,3)/6 of D4 + A2: {(a, alpha): massless [(kind, class, phase of g, phase of s, label)]} and tachyons [(class, phase, phase, norm of the left vector)]"""
    x4, x2 = TT.comp("D4")[1].sum(0) / 6, TT.comp("A2")[1].sum(0) / 3; x, v, f = np.r_[x4, x2], TT.S_, np.array([1., 0, 0, 0])
    S = np.zeros((6, 7)); S[:4, :4], S[4:, 4:] = TT.SIMPLE["D4"], TT.SIMPLE["A2"]
    N = np.array(list(itertools.product(range(-3, 4), repeat=4)), float); bos = N[N.sum(1) % 2 == 1]; N = N + .5; fer = N[N.sum(1) % 2 == 0]; out, tach = {}, {}
    for a, al in itertools.product(range(6), (0, 1)):
        aa = a if a < 4 else a - 6; A, T = [], []
        K = [(3 * g4 + g2, np.r_[p, q]) for g4 in range(4) for g2 in range(3) for p in TT.near("D4", g4, aa * x4, 1.) for q in TT.near("A2", g2, aa * x2, 1.)]
        for kind, R in (("b", bos), ("f", fer)):
            r = R + aa * v + al * f; r = r[(r * r).sum(1) < 1.001]
            for y, (c, k) in itertools.product(r, K):
                e = float(k @ k + y @ y)
                if e > 1.001: continue
                q = c, -k @ x - y @ v + aa / 2 * (x @ x + v @ v), -y @ f + al / 2; lab = tuple(np.round(6 * np.r_[S @ k, y[1:]]).astype(int).tolist()); h = y[0]
                if e < .999: T.append((*q, round(1 + e, 6)))
                elif kind == "b" and abs(h) < .01: A.append(("s", *q, lab))
                elif kind == "b":
                    if h > 0: A.append(("v", *q, lab))
                elif h < 0: A.append(("f", *q, lab))
        out[a, al], tach[a, al] = A, T
    return out, tach


def doors():
    out, tach = rights()
    for (a, c), T in tach.items(): print("sector", a, "with s" if c else "without s", "| massless", dict(C(x[0] for x in out[a, c])), "| doors (class of D4, class of A2, norm): states", {(k[0] // 3, k[0] % 3, k[1]): n for k, n in sorted(C((x[0], x[3]) for x in T).items())})


A = np.array((59.01, 29.59, 8.45)); SM = np.array((41 / 10, -19 / 6, -7.)); MS, MZ, PI2 = 5e17, 91.19, 2 * np.pi
WEYL = {k: 2 / 3 * np.array(v) for k, v in dict(Q=(.1, 1.5, 1), u=(.8, 0, .5), d=(.2, 0, .5), L=(.3, .5, 0), e=(.6, 0, 0)).items()}      # one Weyl field: 2/3 x index of (hypercharge 5/3, weak, colour)


def forces(light, half=0., b8=26.):
    """1/alpha at the string for {kind: masses of the extra pairs}; half: hypercharge push of the eights, above the scale where SU(8) is strong"""
    z = A - SM * np.log(MS / MZ) / PI2
    for k, m in light.items(): z = z - 2 * WEYL[k] * sum(np.log(MS / x) for x in m) / PI2
    return z - np.array([half, 0, 0]) * min(2 * np.pi * z[1] / b8, np.log(MS / MZ)) / PI2


def content():
    """extra pairs, all at one mass m: which contents meet at the string, without superpartners, with only our forces up to it"""
    print("nothing extra", forces({}).round(1))
    for half in (0., 3.2):                                                      # 32 Weyl fields of hypercharge 1/2 in the eights
        out = []
        for n in itertools.product(range(5), range(3), range(7), range(5), range(3)):
            k = dict(zip("QudLe", n, strict=True)); b = min((float(np.ptp(r) / 2), m) for m in 10**np.arange(3, 17.1, .25) for r in [forces({a: [m] * v for a, v in k.items()}, half)]); out.append((round(b[0], 2), f"{b[1]:.0e}", {a: v for a, v in k.items() if v}))
        ok = [o for o in out if o[0] < .5]; print("hypercharge of the eights", half, "| contents", len(out), "| half spread below 0.5:", len(ok), "| by number of Q pairs", dict(sorted(C(o[2].get("Q", 0) for o in ok).items())), "| least by number of Q pairs", {q: min((o for o in out if o[2].get("Q", 0) == q), key=lambda o: o[0]) for q in range(5)})
        for o in sorted(ok, key=lambda o: (sum(o[2].values()), o[0]))[:8]: print("   ", o)


if __name__ == "__main__": {"doors": doors, "content": content}[sys.argv[1]](*sys.argv[2:])
