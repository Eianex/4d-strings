# ruff: noqa: E501, E731, E741
"""build-four27: SU(3) x SU(3) x SU(3) broken by 27 and opposite  (R18079, R18146-R18149, R18180-R18189)

flat : rank of the forces left by D = 0 with one or two opposites (numerical check of the argument by hand)
hand : one loop; one opposite (SU(3)^3 -M3-> colour x SU(2)L x SU(2)R x U(1) -m-> ours) and two opposites (SU(3)^3 -M3-> ours); m from a hidden force of size C, M3 = M (m/M)^(1/(2k-2))
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_four27.py COMMAND
"""
import itertools
import math
import sys

import numpy as np
from build_cube import P2, Z, plain, super_


def lr(n, tri=0):
    """slopes (hypercharge / (5/3), weak, colour) above m with SU(2)R x U(1) whole, three families, n pairs Hu, Hd (one bidoublet each), tri pairs D, D^c"""
    return np.array([.6 * n + 2.4 + .4 * tri, n, -3. + tri])


def flat():
    """D of SU(3)L x SU(3)R for L_i (3 x 3) and opposites: best values with rank of the breaking"""
    rng = np.random.default_rng(3)
    lam = [np.array(z, complex) for z in ([[0, 1, 0], [1, 0, 0], [0, 0, 0]], [[0, -1j, 0], [1j, 0, 0], [0, 0, 0]], [[1, 0, 0], [0, -1, 0], [0, 0, 0]], [[0, 0, 1], [0, 0, 0], [1, 0, 0]], [[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], [[0, 0, 0], [0, 0, 1], [0, 1, 0]], [[0, 0, 0], [0, 0, -1j], [0, 1j, 0]])] + [np.diag([1, 1, -2]).astype(complex) / math.sqrt(3)]
    for opp in (1, 2):
        # only S and nu^c: rows of the neutral 2-vectors (nu^c, S); L^dag L summed = the same for the opposites
        B = rng.normal(size=(opp, 2)) + 1j * rng.normal(size=(opp, 2))
        H = B.conj().T @ B
        w, U = np.linalg.eigh(H)
        A = np.sqrt(np.clip(w, 0, None))[:, None] * U.conj().T
        F = [np.array([[0, 0, 0], [0, 0, 0], [0, *q]]) for q in A] + [np.array([[0, 0, 0], [0, 0, 0], [0, *q]]).conj() for q in B]
        D = max(abs(np.trace(sum(s * f.conj().T @ (t if s > 0 else t.conj()) @ f if side else s * f.conj() @ (t if s > 0 else t.conj()) @ f.T for f, s in zip(F, [1] * len(A) + [-1] * opp, strict=True)))) for t in lam for side in (0, 1))
        act = [1] * len(A) + [-1] * opp                                                     # an opposite turns with the conjugate matrices
        rows = [np.concatenate([((t if s > 0 else -t.conj()) @ f).ravel() for f, s in zip(F, act, strict=True)]) for t in lam] + [np.concatenate([(f @ (t if s > 0 else -t.conj())).ravel() for f, s in zip(F, act, strict=True)]) for t in lam]
        M = np.real(np.array(rows).conj() @ np.array(rows).T)
        print(f"opposites {opp}: rank of the values {int(sum(w > 1e-9))}, bosons of SU(3)L x SU(3)R left without mass {int(sum(np.linalg.eigvalsh(M) < 1e-9))} of 16 (ours: 4; with SU(2)R x U(1): 7)", "largest D", f"{D:.0e}")


def hand():
    lm, lM = np.meshgrid(np.arange(3, 14.01, .05), np.arange(13, 17.7, .02), indexing="ij")
    ms, L10 = 10**lm[:, 0], math.log(10)
    for two in (False, True):
        print("two opposites: SU(3)^3 breaks to ours at M3" if two else "one opposite: M3 leaves SU(2)R x U(1), broken at m")
        for d, n in ((1, 1), (2, 1), (1, 2), (1, 3)):
            up = super_(n) if two else lr(n)
            v = Z - (plain(d) * (lm * L10 - math.log(91.19))[..., None] + up * ((lM - lm) * L10)[..., None]) / P2
            q = np.where(lM > lm, np.ptp(v, axis=-1) / 2, 99)
            a, b = np.unravel_index(q.argmin(), q.shape)
            low = q.min(1)
            ok = ms[low < .5]
            print(f"  light doublets below m {d}, pairs above {n}: best miss {q[a, b]:.2f}, m {ms[a]:.1e}, M3 {10**lM[a, b]:.1e}, 1/alpha {v[a, b].mean():.1f}; miss below 0.5 for m", f"{ok.min():.0e} to {ok.max():.0e}" if len(ok) else "never", "| m 1e4, 1e6, 1e8, 1e10:", low[[20, 60, 100, 140]].round(2).tolist())
            for sets, C in itertools.product((0, 8, 14), (6, 8, 12, 18)):
                best = None
                for k in range(2, 9):
                    y = np.full(len(ms), 30.)
                    for _ in range(80):
                        s = 5.27e17 * np.sqrt(4 * math.pi / y)
                        M3 = s * (ms / s)**(1 / (2 * k - 2))
                        w = Z - (plain(d) * np.log(ms / 91.19)[:, None] + up * np.log(M3 / ms)[:, None]) / P2
                        y = .5 * y + .5 * np.maximum(w.mean(1) - (6 * (2 if two else 1) + sets) * np.log(s / M3) / P2, 1)
                    f = 1.1e18 * np.sqrt(y) * np.exp(-P2 * y / C) / ms
                    q = np.where((f > .2) & (f < 5), np.ptp(w, axis=1) / 2, 99)
                    c = int(q.argmin())
                    if best is None or q[c] < best[0]:
                        best = float(q[c]), k, ms[c], M3[c], y[c]
                if best[0] < 1.5:
                    print(f"     loose sets light above M3 {sets}, hidden size {C}: miss {best[0]:.2f} with order (27 opposite)^{best[1]}, m {best[2]:.0e}, M3 {best[3]:.0e}, 1/alpha at the string {best[4]:.1f}")


if __name__ == "__main__":
    {"flat": flat, "hand": hand}[sys.argv[1]]()
