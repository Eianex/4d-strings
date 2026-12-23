"""Model P: vacuum of the anomalous U(1) first (D-flat, Fayet-Iliopoulos term cancelled exactly by
neutral fields), then the one-loop masses of order m_3/2^2 on top of it.

Units g^2 M_s^2/(48 pi^2) for masses, w = 48 pi^2 |phi|^2/M_s^2 for vevs; V = 1/2 |sum w q + T|^2 +
sum soft w. `flat`: sum w q = -T imposed; V is then the cost sum soft w. The multiplier d is the
D-term that is left, of order soft, and the mass of every other scalar is soft + q.d.
`free`: the true minimum over the neutral vevs. residual = |sum w q + T|^2 / T^2.
sign = -1 repeats all with the opposite Fayet-Iliopoulos term.

    python e6_fi_vacuum.py DIR POINT [m ...]
"""

import pickle
import sys
from collections import Counter
from pathlib import Path

import e6_region_masses as em
import e6_valley_p_masses as vm
import e6_valley_p_quartic as vq
import numpy as np
from scipy.optimize import linprog


def setup(folder, point):
    f = Path(folder) / f"fi_soft_{point}.pkl"
    if not f.exists():
        x = vm.Soft(folder, point)
        f.write_bytes(pickle.dumps((x.s, x.trace, x.terms, x.src)))
    s, trace, terms, src = pickle.loads(f.read_bytes())
    x = vm.Soft.__new__(vm.Soft)
    x.s, x.trace, x.terms, x.src = s, trace, terms, src
    return x


def flat(s, soft, sign, only):
    """min sum soft w with sum w q = -sign T, w >= 0 over `only`: ({i: w}, cost, masses)."""
    on = [i for i in soft if only(s.S[i])]
    q = np.array([s.S[i]["q"] for i in on])
    r = linprog([soft[i] for i in on], A_eq=q.T, b_eq=-sign * s.trace, bounds=(0, None),
                method="highs")
    if r.status:
        return None
    d = -r.eqlin.marginals
    return ({i: w for i, w in zip(on, r.x, strict=True) if w > 1e-7}, r.fun,
            {i: float(s.S[i]["q"] @ d) + soft[i] for i in soft})


def partners(s, i, on):
    """Lowest order at which the fermion of the scalar i gets a mass from the vevs `on`."""
    rows = [k for k, f in enumerate(s.F) if vm.key(f["q"]) == vm.key(s.S[i]["q"])]
    both = sorted({k for j in on for k in (j, s.bar[j])})
    cols = range(len(s.F))
    if s.cubic(rows, cols, set(both)):
        return "1 vev"
    if s.quartic(rows, cols, both, both):
        return "2 vevs"
    kind = {-4: "ub", 2: "db", 6: "eb", -3: "Lb"}.get(s.S[i]["Y"])
    if kind and s.f[kind] and s.some_order(rows, s.f[kind], set(both)):
        return "3 or more"
    return "never"


def main():
    folder, point, *ms = sys.argv[1:]
    x = setup(folder, point)
    s = x.s
    print(point, "T_0 = T_1:", np.allclose(*x.trace), "largest difference",
          np.abs(x.trace[0] - x.trace[1]).max(), "T_e.T",
          [round(float(t @ s.gi @ s.trace), 6) for t in x.trace])
    for m in map(float, ms or (.001, .02, .05, .1, .2, .3162)):
        mass = x.masses(m)
        soft = {i: v[0] + v[1] for i, v in mass.items()}
        qt = {i: v[2] for i, v in mass.items()}
        for sign in (1, -1):
            print(f"m = {m} sign {sign:+d}")
            out = flat(s, soft, sign, vm.neutral)
            if out:
                on, cost, after = out
                neg = {i: v for i, v in after.items() if v < -1e-3 * min(1, (m / .3162)**2)}
                print(f"   exactly D-flat: cost {cost:.4f} (nothing on: 24); vevs",
                      [(s.S[i]["k"], round(qt[i]), round(soft[i], 3), round(w, 2))
                       for i, w in on.items()])
                print("      still negative", sorted(
                    (vq.name(s.S[i]), s.S[i]["k"], round(qt[i]), round(v / (m / .3162)**2, 3),
                     partners(s, i, on)) for i, v in neg.items()), "x (m/0.3162)^2")
            else:
                print("   no D-flat direction of neutral fields")
            keep = s.trace
            s.trace = sign * keep
            on, v, after = x.vacuum(mass, vm.neutral)
            d = sum(w * s.S[i]["q"] for i, w in on.items()) + s.trace
            s.trace = keep
            neg = {i: z for i, z in after.items() if z < -1e-3 * min(1, (m / .3162)**2)}
            print(f"   minimum: V {v:.3f}; residual {d @ s.gi @ d / 48:.4f}; vevs",
                  dict(Counter(s.S[i]["k"] for i in on)), "negative", sorted(
                      (vq.name(s.S[i]), s.S[i]["k"], round(z, 4), partners(s, i, on))
                      for i, z in neg.items()), flush=True)
    assert em


if __name__ == "__main__":
    main()
