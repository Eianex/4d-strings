# ruff: noqa: E501
"""Which direction leaves a mass matrix when a broken vector eats a chiral field (task goldstone-review).

W is invariant under the complexified group: sum_i W_i (T phi)_i = 0 for every phi. One derivative: sum_i W_ij (T phi)_i + sum_i W_i T_ij = 0. At F = 0 the second sum is zero, so
M g = 0 with M = W_ij and g = T v: NO complex conjugate. T runs over the raising and the lowering generators apart (both leave W invariant): g_+ = E v, g_- = E^T v.
With canonical kinetic terms the gaugino mass term is sqrt(2) g lambda (sum_i conj(g_i) psi_i): the eaten fermion is the field ALONG g. The fields that are left are the x with
sum_i conj(g_i) x_i = 0: M restricted to the hermitian complement of g. Taking out conj(g) instead leaves a massless state in and mixes a massive one out.
Same rule for a light direction h of a Yukawa matrix: rows orthogonal to g, that is (1 - g* g^T) Y / |g|^2.

rest(g, n)      orthonormal columns x with sum conj(g_i) x_i = 0 for each row g_i; GOLDSTONE=old in the environment: sum g_i x_i = 0, as b565_walk, real_551d_mp and structure_551d did
signs(d)        second error, found here: in the tables with exact couplings (b565_top_rule_walk.exact, c14c_chosen.exact) the generators of the D terms got the phases of the vertex
                operators, but d["vec"] and d["vec N"], which make g out of the vevs, kept entries 1 of a frame where the couplings have other signs. Then g is not a null vector
                even with the right complement. This puts the phases in (called by b565_walk.setup and a2cubed_alist_walk.setup; not with GOLDSTONE=old)
clear(a, g)     a with its ROWS restricted to that complement, for a list of rows g (not necessarily orthonormal); GOLDSTONE=old: (1 - g g^+) a, as e62f_set_full and allorders_point did
"""

import json
import os

import numpy as np

QUARTIC = {"551D40AD725A": "chosen_551d_quartic.json", "B565D9970A05": "b565_top_rule_quartic.json", "C14C91A0588D": "c14c_chosen_quartic.json"}


def old():
    return os.environ.get("GOLDSTONE", "") == "old"


def rest(g, n, least=1e-9):
    if not len(g):
        return np.eye(n, dtype=complex)
    g = np.asarray(g, complex)
    r = int(np.linalg.matrix_rank(g, least))
    w = np.linalg.svd(g if old() else g.conj())[2]
    return w[r:].conj().T


def clear(a, g, least=1e-9):
    g = np.asarray(g, complex).reshape(-1, len(a))
    if not np.abs(g).max(initial=0):
        return a
    _, s, w = np.linalg.svd(g, full_matrices=False)
    w = w[s > least * s[0]]                                              # orthonormal rows, same span as g
    return a - w.T @ (w.conj() @ a) if old() else a - w.conj().T @ (w @ a)


def signs(d):
    """d["vec"] and d["vec N"] in the frame of the exact couplings, in place. Every block is replaced by the block of the stored generator with the same non-zero entries."""
    if "value" not in d or d.get("vec signs") or old() or not (len(d["vec"]) or len(d["vec N"])):
        return d
    import a2cubed_51_check_rules as ru
    import a2cubed_alist_ceiling as ce
    import a2cubed_filters_all as al

    v = ce.pr.Vac(d["key"])
    c, z3 = v.ru, d["net N"] == 3
    x = {k: int(al.even(v.c, np.array(d["chi"]), 3 if z3 else 2)[0][i]) for k, i in v.c.top.items()}
    gens = []
    for _, r in json.loads((ru.DATA / QUARTIC[d["key"]]).read_text())["generators"]:
        m = {(int(j), int(i)): complex(a, b) for j, i, a, b in r}
        gens += [m, {(i, j): np.conj(z) for (j, i), z in m.items()}]     # the root and its negative
    inv = [int(i) for i in d["ids"]]

    def like(w, rows, cols):
        """The blocks (rows, cols) of the generators with the non-zero entries of w, each with its generator."""
        out = []
        for g in gens:
            z = np.array([[g.get((a, b), 0) for b in cols] for a in rows])
            if ((np.abs(z) > 1e-6) == (np.abs(w) > 1e-6)).all():
                assert np.abs(z.imag).max() < 1e-9
                q = np.round(np.abs(z) ** 2 * 2) / 2                      # moduli 1 and 1/sqrt(2)
                assert np.abs(q - np.abs(z) ** 2).max() < 1e-6
                out.append((np.sign(z.real) * np.sqrt(q), g))
        assert out, "no stored generator with this pattern"
        return out

    if z3:
        p = -(d["phase"]["L"] + d["phase"]["Hu"]) % 3
        d["vec N"] = [[like(w, [c.neutral[k] for k in c.by["1"] if x[k] == s], inv)[0][0] for w in ws] for ws, s in zip(d["vec N"], (p, -p % 3), strict=True)]
    else:
        odd = [c.neutral[k] for k in c.by["1"] if x[k]]
        d["vec N"] = [like(w, odd, inv)[0][0] for w in d["vec N"]]
    ee, eb = ([i for _, i in ru.legs(c, "eb e")[j]] for j in (1, 0))
    d["vec"] = [(like(a, ee, inv)[0][0], like(b, eb, inv)[0][0]) for a, b in d["vec"]]
    d["vec signs"] = True
    return d
