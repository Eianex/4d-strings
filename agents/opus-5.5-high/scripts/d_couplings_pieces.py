# ruff: noqa: E501
r"""M15: which heavy d carries p to nu K+ at the seven stored points (task d-couplings).  The amplitude is a sum over two T fields a, b: (Q L a)(u d b)* [(M M^+)^-1]_ab, so a light T can
lend its small mass to another one.  Program of m15_physics_sixth.one with the exact sizes of d_couplings_m15.py; its intermediate arrays are read by wrapping einsum and matrix.
Terms of more than one vev are draws (five seeds, median): orders of magnitude.   python d_couplings_pieces.py LABELS.pkl EXACT.json OUT.json
"""

import json
import sys
from collections import defaultdict

import d_couplings_m15 as dm
import m15_physics_sixth as sx
import numpy as np
from m15_physics_sizes import points

LIMIT = 1 / 2.27e15**2                                                        # amplitude at the limit on p to nu K+, GeV^-2 (m15_physics_sixth.rate_years)


def main(labels, low, out, draws=5):
    d, res = json.load(open(low)), []
    low = {k: [r for v in d[k].values() for r in v] for k in ("cubics", "quartics")}
    einsum, matrix, seen = np.einsum, sx.matrix, defaultdict(list)

    def spy(s, *a, **k):
        r = einsum(s, *a, **k)
        if s == "dij,ia,jb->dab":
            seen["c"].append(r)
        return r

    def mass(p, z, t, rng):
        seen["m"].append((z, matrix(p, z, t, rng)))
        return seen["m"][-1][1]

    sx.matrix = mass
    for name, on, logs, x, _ in points():
        p, big, part, ms = dm.Exact(labels, on, logs, "exact", low), 5.27e17 * np.sqrt(4 * np.pi / x), defaultdict(list), []
        for seed in range(draws):
            seen.clear()
            np.einsum = spy
            sx.one(p, seed, big)
            np.einsum = einsum
            (z, m), (dn, ud) = seen["m"][0], seen["c"][1:3]
            g = np.linalg.pinv(m @ m.conj().T, rcond=1e-26)

            def amp(a, b, dn=dn, ud=ud, g=g, big=big):
                f = lambda u, v: abs(u[a] @ g[np.ix_(a, b)] @ v[b].conj())  # noqa: E731, B023
                return max(np.linalg.norm([f(dn[:, -1, k], ud[:, -1, 1]) for k in range(3)]), np.linalg.norm([f(dn[:, 1, k], ud[:, -1, -1]) for k in range(3)])) / big**2 / LIMIT

            n = [p.nm[j].replace("d", "T") for j in z]
            part["all"].append(amp([0, 1, 2], [0, 1, 2]))
            for a in range(3):
                for b in range(3):
                    part[f"{n[a]} (Q L), {n[b]} (u d)"].append(amp([a], [b]))
            ms.append(big / np.sqrt(np.abs(np.diag(g))))
        res.append({"point": name, "1 / sqrt of the diagonal of (M M^+)^-1, GeV": {a: float(f"{v:.1e}") for a, v in zip(n, np.median(ms, 0), strict=True)},
                    "amplitude over the limit": {k: float(f"{np.median(v):.1e}") for k, v in part.items()}})
        print(json.dumps(res[-1]), flush=True)
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:4])
