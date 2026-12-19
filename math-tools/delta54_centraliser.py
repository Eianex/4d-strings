"""Part 9 §2: the full centraliser search for a Δ(54) extension in the Leech 3-family model.

Setting (parts 7–8): `strings4d.z6ii_chirality.model(1728)`. Γ is even unimodular of signature
(22, 6), glued from a left lattice L = Λ ∩ F^⊥ (Leech coordinates, norm x·x/8) and a right lattice
R = (A2 + D4)(−1). The twist is g = 6A ⊕ θ. M₁ = N₁/(1 − g)N₁* ≅ (ℤ/3)² labels the three families
and carries Δ(27); Δ(54) = Δ(27) ⋊ ℤ2 needs one more symmetry that acts on M₁ as −1.

**Which σ are symmetries.** As in part 8, a symmetry of the orbifold must

1. preserve Γ;
2. preserve the left/right split, i.e. be an isometry of the majorant G₊ = p_L² + p_R² as well
   as of G (it is an automorphism of the Narain CFT at this point);
3. commute with g;
4. fix the chiral shift h modulo I*, where I = Γ^g.

Part 8 searched only σ = τ ⊕ ±g^j. Here we compute the **whole** group allowed by 1–3:

    C = { σ ∈ GL(Γ) : σ preserves G₊, G and the bilinear form (x, g y) }.

Preserving (x, y) and (x, g y) for all x, y is the same as σ g = g σ. C is finite because G₊ is
positive definite. It is computed with PARI's `qfauto` (Plesken–Souvignier), which accepts several
forms, the first positive definite. Then we push C to the finite data that matter:

* its action on M₁ (a matrix in GL(2, 𝔽₃)),
* its action on the class of h in (I ⊗ ℚ)/I*,

and find, by a closure over the generators, every pair (action on M₁, image of h). Δ(54) exists
in this model iff (−1, h) is in that set. Exact integer arithmetic; the generators returned by
PARI are re-checked against all three forms.

Usage: python math-tools/delta54_centraliser.py        (≈ 1 min)
"""

from __future__ import annotations

import itertools
import sys
from collections import deque
from pathlib import Path

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))


def _to_int(m: sp.Matrix) -> np.ndarray:
    assert all(x.is_integer for x in m)
    return np.array(m.applyfunc(int).tolist(), dtype=object)


def _den(m: sp.Matrix) -> int:
    return int(sp.ilcm(*[sp.Rational(x).q for x in m]))


def _kernel_rows(mat: sp.Matrix) -> sp.Matrix:
    """Integer basis (rows) of the saturated lattice {c ∈ ℤ^rows : c·mat = 0}."""
    from strings4d.leech import _int_row_reduce
    d = _den(mat)
    _, u, r = _int_row_reduce(np.array((mat * d).applyfunc(int).tolist(), dtype=object))
    return sp.Matrix(u[r:])


def qfauto_group(forms: list[np.ndarray]) -> tuple[int, list[np.ndarray]]:
    """Order and generators (row convention v ↦ v T) of the group preserving every form."""
    import cypari2
    pari = cypari2.Pari()
    pari.allocatemem(2 * 10**9, silent=True)
    n = len(forms[0])
    pf = [pari.matrix(n, n, [int(x) for x in np.asarray(f).flatten()]) for f in forms]
    res = pari.qfauto(pari.vector(len(pf), pf))
    order = int(res[0])
    gens = []
    for mtx in res[1]:
        col = np.array([[int(mtx[i, j]) for j in range(n)] for i in range(n)], dtype=object)
        t = col.T                                         # PARI acts on columns: x ↦ M x
        for f in forms:
            assert ((t.dot(f)).dot(t.T) == f).all()      # re-check every form exactly
        gens.append(t)
    return order, gens


def run() -> dict:
    from yukawa_leech import Instantons

    from strings4d.z6ii_chirality import invariant_basis, model, shift_cosets

    m = model(1728)
    G, A, coords = m.gram, m.action_in_basis(1), m.coords
    gp = coords * sp.diag(sp.eye(24) / 8, m.gn) * coords.T          # majorant p_L² + p_R²
    dp = _den(gp)
    forms = [_to_int(gp * dp), _to_int(G), _to_int(G * A.T)]
    a_i = _to_int(A)
    res: dict = {"majorant scale": dp}
    order, gens = qfauto_group(forms)
    res["|C|"] = order
    res["n_gens"] = len(gens)
    for t in gens:
        assert (t.dot(a_i) == a_i.dot(t)).all()                    # commutes with g
    # ------------------------------------------------------------------ action on M1
    inst = Instantons(1, m)
    b1, g1 = inst.b1, inst.g1
    to_n1 = G * b1.T * g1.inv()                                   # Γ coords -> N1 coords
    dn = _den(to_n1)
    to_n1_i = _to_int(to_n1 * dn)
    b1_i = _to_int(b1)
    sinv = inst.Sinv
    ds = _den(sinv)
    sinv_i = _to_int(sinv * ds)

    def cls(v_n1: np.ndarray) -> tuple:
        """Class in M1 of an integer N1-coordinate row (residues of v S⁻¹ · ds mod ds)."""
        return tuple(int(x) % ds for x in v_n1.dot(sinv_i))

    n1 = b1_i.shape[0]
    zero = cls(np.zeros(n1, dtype=object))
    units = [np.array([int(i == j) for j in range(n1)], dtype=object) for i in range(n1)]
    allcls: dict = {}
    for u in units:
        allcls.setdefault(cls(u), u)
    basis, table = None, {}
    for c1, c2 in itertools.combinations([c for c in allcls if c != zero], 2):
        span = {tuple((a * x + b * y) % ds for x, y in zip(c1, c2, strict=True)): (a, b)
                for a in range(3) for b in range(3)}
        if len(span) == 9:
            basis, table = (allcls[c1], allcls[c2]), span
            break
    assert basis is not None
    res["|M1|"] = int(abs(inst.S.det()))

    def m1_matrix(t: np.ndarray) -> tuple:
        """Matrix over F3 (rows = images of u1, u2) of σ on M1."""
        x = b1_i.dot(t).dot(to_n1_i)                              # σ on N1, × dn
        assert all(int(v) % dn == 0 for v in x.flatten())
        x = np.array([[int(v) // dn for v in row] for row in x], dtype=object)
        return tuple(table[cls(u.dot(x))] for u in basis)

    # ------------------------------------------------------------------ action on h mod I*
    ib = _kernel_rows(A - sp.eye(28))                          # I = Γ^g, rows in Γ coords
    a_sh = next(a for key, a in sorted(shift_cosets(m).items()) if any(key))
    b1i, _ = invariant_basis(m, 1)
    h = (sp.Matrix([a_sh]) * b1i / 6) * m.form * coords.T * G.inv()  # Γ coordinates
    dh = _den(h)
    h_i = _to_int(h * dh)[0]
    pair = _to_int(G * ib.T)                                      # pairing with I

    def h_key(hv: np.ndarray) -> tuple:
        """Class of hv/dh modulo I*: its pairing with I, modulo ℤ (× dh)."""
        return tuple(int(x) % dh for x in hv.dot(pair))

    # ------------------------------------------------------------------ small actions
    orb = {h_key(h_i): h_i}                                       # orbit of h mod I*
    stack = [h_i]
    while stack:
        v = stack.pop()
        for t in gens:
            w = v.dot(t)
            if h_key(w) not in orb:
                orb[h_key(w)] = w
                stack.append(w)
    hkeys = list(orb)
    hidx = {k: i for i, k in enumerate(hkeys)}
    hperm = [tuple(hidx[h_key(orb[k].dot(t))] for k in hkeys) for t in gens]
    h0 = hidx[h_key(h_i)]
    rb = _kernel_rows(coords[:, :24])                             # R = right-moving part
    ri = _restriction(rb, G)
    ii = _restriction(ib, G)
    gm = [np.array(m1_matrix(t), dtype=np.int64) for t in gens]
    gr = [ri(t) for t in gens]
    gi = [ii(t) for t in gens]
    theta_pows = set()
    p_ = np.array([[int(i == j) for j in range(28)] for i in range(28)], dtype=object)
    for _ in range(6):
        theta_pows.add(_key(ri(p_)))
        p_ = p_.dot(a_i)
    theta_r = ri(a_i).astype(float)
    # ------------------------------------------------------------------ closure
    e2, e6 = np.eye(2, dtype=np.int64), np.eye(6, dtype=np.int64)
    start = (_key(e2), h0, _key(e6), _key(e6))
    parent: dict = {start: None}
    todo = deque([start])
    while todo:
        st = todo.popleft()
        a2, hi, r6, i6 = (np.array(st[0]).reshape(2, 2), st[1], np.array(st[2]).reshape(6, 6),
                          np.array(st[3]).reshape(6, 6))
        for k in range(len(gens)):
            nk = (_key((a2 @ gm[k]) % 3), hperm[k][hi], _key(r6 @ gr[k]), _key(i6 @ gi[k]))
            if nk not in parent:
                parent[nk] = (st, k)
                todo.append(nk)

    def element(st) -> np.ndarray:
        word = []
        while parent[st] is not None:
            st, k = parent[st]
            word.append(k)
        el = np.array([[int(i == j) for j in range(28)] for i in range(28)], dtype=object)
        for k in reversed(word):
            el = el.dot(gens[k])
        return el

    minus, transv = _key(2 * e2), _key(np.array([[1, 0], [1, 1]]))
    image = {st[0] for st in parent}
    fix = [st for st in parent if st[1] == h0]
    res["image of C on M1"] = len(image)
    res["h-orbit size"] = len(hkeys)
    res["image of Stab(h) on M1"] = len({st[0] for st in fix})
    res["-1 in image of Stab(h)"] = any(st[0] == minus for st in fix)
    res["-h == h mod I*"] = h_key(-h_i) == h_key(h_i)
    idk = _key(e6)
    for name, mk in (("-1", minus), ("transvection", transv)):
        sts = [st for st in fix if st[0] == mk]
        phases = [susy_phase(np.array(st[2]).reshape(6, 6), theta_r, ri.gram) for st in sts]
        res[f"{name}: (R, I) classes"] = len(sts)
        res[f"{name}: orientation-reversing on R"] = sum(ph is None for ph in phases)
        res[f"{name}: supercharge-preserving"] = sum(ph == 0 for ph in phases)
        res[f"{name}: supercharge phases (deg)"] = sorted({ph for ph in phases if ph is not None})
        good = [st for st in sts if st[2] in theta_pows and st[3] == idk]
        res[f"{name}: left-only with tau = 1"] = len(good)
        res[f"witness {name}"] = element(good[0] if good else sts[0]) if sts else None
    res["witness"] = res["witness -1"]
    # part 10: (action on M1, right-moving plane angles) over Stab(h); None = CP-type
    res["stab(h): (M1, angles)"] = {
        (st[0], plane_angles(np.array(st[2]).reshape(6, 6), theta_r, ri.gram)) for st in fix}
    return res


def _key(m: np.ndarray) -> tuple:
    return tuple(int(x) for x in np.asarray(m).flatten())


class _restriction:
    """σ ↦ the matrix of σ on the sublattice with basis rows `b` (Γ coordinates)."""

    def __init__(self, b: sp.Matrix, G: sp.Matrix):
        self.b = _to_int(b)
        self.gram = np.array((b * G * b.T).applyfunc(int).tolist(), dtype=np.int64)
        proj = G * b.T * (b * G * b.T).inv()
        self.d = _den(proj)
        self.p = _to_int(proj * self.d)

    def __call__(self, t: np.ndarray) -> np.ndarray:
        x = self.b.dot(t).dot(self.p)
        assert all(int(v) % self.d == 0 for v in x.flatten())
        return np.array([[int(v) // self.d for v in row] for row in x], dtype=np.int64)


def plane_angles(s: np.ndarray, theta: np.ndarray, gram: np.ndarray) -> tuple | None:
    """(β6, β3, β2) in degrees: the rotation angles of σ_R on the Φ6, Φ3 and Φ2 planes of R ⊗ ℝ,
    with the orientation of the Φ3/Φ6 planes fixed by θ (θ rotates by +360°/d) and the Φ2 plane
    oriented by the Gram form (θ = −1 there, so that orientation is a convention). None for an
    orientation-reversing σ_R. Part 10 uses it for the R-charges of the superpotential."""
    import math

    import scipy.linalg as sl
    i6 = np.eye(6)
    polys = {6: theta @ theta - theta + i6, 3: theta @ theta + theta + i6, 2: theta + i6}
    beta = {}
    for d, k in polys.items():
        b = sl.null_space(k.T).T                                  # rows v with v k = 0
        x = (b @ s) @ np.linalg.pinv(b)
        if np.linalg.det(x) < 0:
            return None
        if d in (3, 6):
            phi = 2 * math.pi / d
            j = ((b @ theta) @ np.linalg.pinv(b) - math.cos(phi) * np.eye(2)) / math.sin(phi)
        else:
            c = np.linalg.inv(np.linalg.cholesky(b @ (-gram if gram[0, 0] < 0 else gram) @ b.T))
            j = np.linalg.inv(c) @ np.array([[0.0, 1.0], [-1.0, 0.0]]) @ c
        beta[d] = round(math.degrees(math.atan2(-np.trace(x @ j) / 2, np.trace(x) / 2))) % 360
    return beta[6], beta[3], beta[2]


def susy_phase(s: np.ndarray, theta: np.ndarray, gram: np.ndarray) -> int | None:
    """Rotation of the θ-invariant right-moving spinor by σ_R (row convention, R coordinates).

    σ_R commutes with θ, so it acts on the three θ-planes of R ⊗ ℝ (types Φ6, Φ3, Φ2) by rotations
    β6, β3, β2 or by a reflection. The invariant spinor (the 4D supercharge) picks up the phase
    e^{i(β6 + β3 + β2)/2}; it is preserved (up to (−1)^F) iff the sum is 0 mod 360°. The Φ2 plane
    (θ = −1 there) has no orientation fixed by θ: the result is 0 if either orientation gives 0.
    Returns None for an orientation-reversing σ_R (CP-type), else the smaller of the two sums
    (degrees, mod 360). Floating point; the angles are multiples of 60° and are rounded."""
    import math

    import scipy.linalg as sl
    i6 = np.eye(6)
    polys = {2: theta + i6, 3: theta @ theta + theta + i6, 6: theta @ theta - theta + i6}
    beta = {}
    for d, k in polys.items():
        b = sl.null_space(k.T).T                                  # rows v with v k = 0
        x = (b @ s) @ np.linalg.pinv(b)
        if np.linalg.det(x) < 0:
            return None
        if d in (3, 6):
            phi = 2 * math.pi / d
            j = ((b @ theta) @ np.linalg.pinv(b) - math.cos(phi) * np.eye(2)) / math.sin(phi)
        else:
            c = np.linalg.inv(np.linalg.cholesky(b @ (-gram if gram[0, 0] < 0 else gram) @ b.T))
            j = np.linalg.inv(c) @ np.array([[0.0, 1.0], [-1.0, 0.0]]) @ c
        beta[d] = round(math.degrees(math.atan2(-np.trace(x @ j) / 2, np.trace(x) / 2)))
    sums = {(beta[6] + beta[3] + beta[2]) % 360, (beta[6] + beta[3] - beta[2]) % 360}
    return min(sums)


def verify_witness(w: np.ndarray) -> dict:
    """Independent checks of a witness σ (Γ coordinates, row convention), with sympy and
    the part-8 class map `Instantons.m1_class`."""
    from yukawa_leech import Instantons

    from strings4d.z6ii_chirality import invariant_basis, model, shift_cosets
    m = model(1728)
    G, A, coords = m.gram, m.action_in_basis(1), m.coords
    s = sp.Matrix(w.tolist())
    gp = coords * sp.diag(sp.eye(24) / 8, m.gn) * coords.T
    out = {"integral": all(x.is_integer for x in s), "det": s.det(),
           "preserves G": s * G * s.T == G, "preserves G+": s * gp * s.T == gp,
           "commutes with g": s * A == A * s}
    order = next(k for k in range(1, 200) if s ** k == sp.eye(28))
    out["order"] = order
    inst = Instantons(1, m)
    b1, g1 = inst.b1, inst.g1
    x = b1 * s * G * b1.T * g1.inv()                             # σ on N1 coordinates
    e = sp.eye(b1.rows)
    base = [inst.m1_class(e.row(i)) for i in range(b1.rows)]
    out["acts as -1 on M1 (part-8 class map)"] = all(
        inst.m1_class(x.row(i)) == tuple((-v) % 1 for v in base[i]) for i in range(b1.rows))
    xk, m1_order = x, 1
    while not all(inst.m1_class(xk.row(i)) == base[i] for i in range(b1.rows)):
        xk, m1_order = xk * x, m1_order + 1
    out["order on M1"] = m1_order
    ib = _kernel_rows(A - sp.eye(28))
    a_sh = next(a for key, a in sorted(shift_cosets(m).items()) if any(key))
    b1i, _ = invariant_basis(m, 1)
    h = (sp.Matrix([a_sh]) * b1i / 6) * m.form * coords.T * G.inv()
    out["fixes h mod I*"] = all(v.is_integer for v in (h * s - h) * G * ib.T)
    tau = ib * s * G * ib.T * (ib * G * ib.T).inv()               # σ on I, I coordinates
    out["tau = +1 on I"] = tau == sp.eye(6)
    out["tau = -1 on I"] = tau == -sp.eye(6)
    out["trace on I"] = tau.trace()
    out["trace on Gamma"] = s.trace()
    rb = _kernel_rows(coords[:, :24])
    sr = rb * s * G * rb.T * (rb * G * rb.T).inv()                # σ on R, R coordinates
    th = rb * A * G * rb.T * (rb * G * rb.T).inv()
    out["sigma_R = theta^j"] = any(sr == th ** j for j in range(6))
    # is σ a ± power of g on N1?
    gn1 = b1 * A * G * b1.T * g1.inv()
    out["±g^j on N1"] = any(x == e * gn1 ** j for e in (1, -1) for j in range(6))
    return out


def main() -> None:
    res = run()
    for k, v in res.items():
        if not k.startswith("witness"):
            print(f"{k}: {v}")
    for name in ("-1", "transvection"):
        if res[f"witness {name}"] is not None:
            print(f"witness {name}:", verify_witness(res[f"witness {name}"]))


if __name__ == "__main__":
    main()
