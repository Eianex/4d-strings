# ruff: noqa: E501
"""Zeros of F and D of the SU(3)^7 model on the fields even under a matter parity (task su3-7-vacuum).

Parity = (-1)^(number of C, P, F) times an element of the torus of Y2 x X1 (signs of an index).  All odd vevs are zero, so the F terms of odd fields vanish
to every degree and the parity is exact in the vacuum.  X1 sign: index 1 even, index 2 odd (with hypercharge, the parity of Q, u, e, d(index 2) is odd).
Run: python FILE TOP CASE(29|27|36|64) SEEDS(a-b) STARTS OUT.jsonl [LAW] [SIZE]
"""

import json
import sys
import time

import numpy as np
import su3_7_zero as sz

CASES = {"64": None, "36": ((0, 0, 0), (0, 0, 0)), "29": ((0, 0, 0), (1, 0, 1)), "27": ((0, 1, 1), (1, 0, 1))}


def parity(v, case):
    """0 even, 1 odd, for the variables of su3_7_poly.Vars."""
    out = np.zeros(len(v.names), int)
    if CASES[case] is None:
        return out
    ty, tx = CASES[case]
    for i, nm in enumerate(v.names):
        w = v.weight[i]
        a, b = int(w[2]), int(w[3])
        c, d = int(w[4]), int(w[5])
        out[i] = (ty[0] * a + (ty[0] + ty[1]) * b + tx[0] * c + (tx[0] + tx[1]) * d + (nm[0] in "CPF")) % 2
    return out


def flat_dims(m, w, z, on):
    """Real flat directions of (F, D) on the support, not counting gauge directions: (all, gauge)."""
    fun, _ = sz.equations(m, w, on)
    _, j = fun(np.concatenate([z.real[on], z.imag[on]]))
    s = np.linalg.svd(j, compute_uv=False)
    null = 2 * len(on) - int((s > 1e-9 * s[0]).sum())
    t = np.array([1j * (g @ z) for g in m.g])
    r = np.linalg.matrix_rank(np.hstack([t.real, t.imag]), 1e-8)
    return null, int(r)


def leftovers(m, z, seed, law):
    out = {}
    for s, (a, b, gx, gy, v) in m.spectrum(z, seed, law).items():
        out[s] = min(a, b) - int((v > 1e-9).sum()) - min(gx, gy)
    return out


def main(top, case, seeds, starts, out, law="A", size=1.0):
    m = sz.Model(top)
    v = m.vars["N"]
    on = np.flatnonzero(parity(v, case) == 0)
    print("case", case, len(on), "even fields", flush=True)
    a, b = map(int, seeds.split("-"))
    with open(out, "a") as fh:
        for seed in range(a, b + 1):
            w = m.w(seed, law)
            rng = np.random.default_rng([seed, 78])
            for k in range(starts):
                t0 = time.time()
                x = rng.normal(size=2 * len(on)) * np.exp(rng.normal(size=2 * len(on)) * (k % 3) * 0.5)
                x *= (size / (x @ x)) ** 0.5
                fun, full = sz.equations(m, w, on, size)
                x, r = sz.lm(fun, x)
                z = full(x)
                if r > 1e-11:
                    print(seed, k, f"no zero {r:.1e} [{time.time() - t0:.0f} s]", flush=True)
                    continue
                st, _ = m.group(z / size**0.5)
                bl = {b: round(float(np.linalg.norm(z[[i for i, y in enumerate(v.names) if y == b]])), 2) for b in dict.fromkeys(v.names)}
                rec = {"seed": seed, "start": k, "law": law, "top": top, "case": case, "group": st, "flat, gauge": flat_dims(m, w, z, on), "left": leftovers(m, z, seed, law), "blocks": bl, "residual": r, "max": float(np.abs(z).max())}
                print(rec, f"[{time.time() - t0:.0f} s]", flush=True)
                fh.write(json.dumps({**rec, "z": [[x.real, x.imag] for x in z]}) + "\n")
                fh.flush()


if __name__ == "__main__":
    a = sys.argv
    main(int(a[1]), a[2], a[3], int(a[4]), a[5], a[6] if len(a) > 6 else "A", float(a[7]) if len(a) > 7 else 1.0)
