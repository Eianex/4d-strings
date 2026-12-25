# ruff: noqa: E501
r"""F = D = 0 in the Z4^R set of content 28, followed from degree K0 to K1 of W (task a2cubed-28-z4r).

Starts: D-flat points of the sets of a2cubed_28_z4r_sets.py with random phases. Solved: V < 1e-30 with all F, the 11 Cartan D and the
hidden root generators; same coefficients, higher terms added one degree at a time. Shift = largest change of |v| of a field.
Run: python FILE F28.pkl SYM.json TERMS.pkl HC LAB.pkl SETS.json K0 K1 DRAWS STARTS SECONDS OUT.json [SEED]
"""

import json
import sys
import time

import numpy as np
from a2cubed_28_z4r_vacuum import Model, report
from scipy.optimize import linprog


def dflat(M, on, rng):
    """Random D-flat |a|^2 on the positions `on`: a mean of random vertices, largest least value favoured."""
    B2 = np.abs(M.B) ** 2
    A = (B2.T @ M.Q)[on].T
    n = len(on)
    y = np.zeros(n)
    for w in rng.dirichlet(np.ones(4)):
        r = linprog(rng.exponential(size=n) + 0.2, A_eq=A, b_eq=M.xi, bounds=(rng.uniform(0, 4e-3), 0.12), method="highs")
        if r.status:
            r = linprog(np.ones(n), A_eq=A, b_eq=M.xi, bounds=(0, None), method="highs")
        y += w * r.x
    return y


def main(f28, sym, terms, hc, lab, sets, k0, k1, draws, starts, seconds, out, seed=1):
    t0, k0, k1 = time.time(), int(k0), int(k1)
    M = Model(f28, sym, terms, hc, k1, lab)
    n = len(M.n0)
    at = {i: k for k, i in enumerate(M.n0)}
    pool = [s[1] for s in json.load(open(sets))][:40]
    rng = np.random.default_rng(int(seed))
    rows = []
    print("ready", round(time.time() - t0), "s", flush=True)
    for d in range(int(draws)):
        state = rng.bit_generator.state
        M.draw(rng)
        done = 0
        for s in range(int(starts)):
            if time.time() - t0 > float(seconds):
                break
            on = np.array([at[i] for i in pool[rng.integers(len(pool))]])
            a = np.zeros(n, complex)
            a[on] = np.sqrt(dflat(M, on, rng)) * np.exp(2j * np.pi * rng.random(len(on)))
            y, V = M.solve(np.r_[a.real, a.imag], k0, 500)
            r = report(M, y, k0)
            if V > 1e-30 or r["rank"] < 11:
                rows.append({"draw": d, "k": k0, "V": V, **r})
                continue
            chain = [{"k": k0, "V": V, **r, "y": y.tolist()}]
            for k in range(k0 + 1, k1 + 1):
                z, V = M.solve(y, k, 1500)
                m = lambda u: np.abs(u[:n] + 1j * u[n:])  # noqa: E731
                chain.append({"k": k, "V": V, "shift": float(np.abs(m(z) - m(y)).max()), **report(M, z, k), "y": z.tolist()})
                y = z
                if V > 1e-30:
                    break
            rows.append({"draw": d, "chain": chain, "seed": int(seed), "state": state})
            done += 1
            print(d, s, " | ".join(f"k {c['k']} V {c['V']:.0e} shift {c.get('shift', 0):.3f} on {c['on']} max {c['max']:.2f} small {c['small'][0]:.0e} rank {c['rank']}" for c in chain), round(time.time() - t0), "s", flush=True)
        tried = [r for r in rows if r["draw"] == d]
        print("draw", d, "starts", len(tried), "solved at the first degree", sum("chain" in r for r in tried), "to the last with V < 1e-30",
              sum("chain" in r and r["chain"][-1]["k"] == k1 and r["chain"][-1]["V"] < 1e-30 for r in tried), flush=True)
    json.dump({"n0": M.n0, "k": [k0, k1], "seed": int(seed), "rows": rows}, open(out, "w"), default=int)


if __name__ == "__main__":
    main(*sys.argv[1:])
