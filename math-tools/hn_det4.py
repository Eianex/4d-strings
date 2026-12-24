"""Part 7 §3: determinant 4 at the open HN ranks of the rigid gauge lattices I.

Setting (part 5 §4, part 6 §4): F ⊂ I even, rank r, det F = d below the threshold T_r of the
candidate HN polygon. Every root of F is a root of I, so the root system Φ(F) must embed in the
gauge root system Φ(I). Part 5 excluded d = 1, 2, 3 by gluing to A1, E7, A2, E6. Here d = 4.

**Discriminant forms of det 4** (`literature`: Nikulin 1980 §1; Conway–Sloane SPLAG ch. 15):
* r odd: F*/F = ℤ/4 with q = a/8, a odd, and Milgram gives r ≡ a (mod 8).
* r even: F*/F = (ℤ/2)², with q = u (values 0, 0, ½; signature 0), v (½, ½, ½; 4), or
  (±¼, ±¼, ½) with signature 2 (¼, ¼), 0 (¼, −¼), 6 (−¼, −¼).

**The partner.** D_m (m ≥ 3) has q = m/8 on ℤ/4 if m is odd and (m/8, m/8, ½) if m is even.
So D_{24−r} has exactly the form −q_F in every case except r ≡ 0 (mod 8) with q_F = (¼, −¼), where
A1 ⊕ E7 does (¼ ⊕ ¾). Gluing F ⊕ G gives an even unimodular U of rank 24: a Niemeier lattice, with
F = G^⊥ (Nikulin, Prop. 1.6.1). G is spanned by roots, so U is not the Leech lattice, G's roots
lie in Φ(U), and Φ(F) = Φ(U) ∩ G^⊥ contains **every component of Φ(U) that G does not touch**.

The test is conservative: by default the roots that a touched component leaves orthogonal to G
are dropped (`minimal=True`), so no classification of root subsystems is used. If even that
smaller Φ(F) cannot sit in Φ(I) (`lattice_degree.can_embed`, itself conservative), d = 4 is
excluded at that rank. With `minimal=False` the standard orthogonal root systems are added
(D_m ⊂ D_n: D_{n−m}; in E8: D4, A3, A1², ∅, ∅ for m = 4…8; in E7: A1³, A1, A1 for m = 4, 5, 6;
in E6: ∅; A1 ⊂ A_n: A_{n−2}, ⊂ D_n: A1 D_{n−2}, ⊂ E6, E7, E8: A5, D6, E7; E7 ⊂ E8: A1).

Usage: python math-tools/hn_det4.py
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lattice_degree as LD  # noqa: E402

# The 23 Niemeier root systems (Conway–Sloane SPLAG ch. 16, Table 16.1); the Leech lattice has none.
NIEMEIER = [
    "D24", "D16 E8", "E8 E8 E8", "A24", "D12 D12", "A17 E7", "D10 E7 E7", "A15 D9", "D8 D8 D8",
    "A12 A12", "A11 D7 E6", "E6 E6 E6 E6", "A9 A9 D6", "D6 D6 D6 D6", "A8 A8 A8", "A7 A7 D5 D5",
    "A6 A6 A6 A6", "A5 A5 A5 A5 D4", "D4 D4 D4 D4 D4 D4", "A4 A4 A4 A4 A4 A4", " ".join(["A3"] * 8),
    " ".join(["A2"] * 12), " ".join(["A1"] * 24),
]


def _rank(x: str) -> int:
    return int(x[1:])


def _d(n: int) -> list[str]:
    """The root system D_n for small n (D1 = ∅, D2 = A1², D3 = A3)."""
    return [] if n <= 1 else ["A1", "A1"] if n == 2 else ["A3"] if n == 3 else [f"D{n}"]


def perp_of_d(m: int, host: str) -> list[str] | None:
    """Roots of `host` orthogonal to a D_m (m ≥ 4) inside it; None if D_m does not fit."""
    k, n = host[0], _rank(host)
    if k == "D" and n >= m:
        return _d(n - m)
    if k == "E":
        table = {6: {4: [], 5: []}, 7: {4: ["A1"] * 3, 5: ["A1"], 6: ["A1"]},
                 8: {4: ["D4"], 5: ["A3"], 6: ["A1", "A1"], 7: [], 8: []}}
        return table[n].get(m)
    return None


def perp_of_a1(host: str) -> list[str]:
    k, n = host[0], _rank(host)
    if k == "A":
        return [f"A{n - 2}"] if n >= 3 else []
    if k == "D":
        return ["A1"] + _d(n - 2)
    return {6: ["A5"], 7: ["D6"], 8: ["E7"]}[n]


def perp_of_e7(host: str) -> list[str] | None:
    return {"E7": [], "E8": ["A1"]}.get(host)


def partners(r: int) -> list[str]:
    """The partner(s) G of rank 24 − r with q_G = −q_F, over all det-4 forms of rank r."""
    m = 24 - r
    out = [f"D{m}"]
    if r % 8 == 0:
        out.append("A1 E7")
    return out


def forced_root_systems(r: int, minimal: bool = True) -> list[tuple[str, str, list[str]]]:
    """[(Niemeier, partner placement, Φ(F) ⊇ ...)] for a det-4 even lattice F of rank r."""
    out = []
    for name in NIEMEIER:
        comps = name.split()
        for g in partners(r):
            parts = g.split()
            if len(parts) == 1:                         # G = D_m, one component
                m = _rank(parts[0])
                for i, h in enumerate(comps):
                    p = perp_of_d(m, h)
                    if p is None:
                        continue
                    rest = comps[:i] + comps[i + 1:] + ([] if minimal else p)
                    out.append((name, f"D{m} in {h}", rest))
            else:                                       # G = A1 + E7, in different components
                for i, h7 in enumerate(comps):
                    p7 = perp_of_e7(h7)
                    if p7 is None:
                        continue
                    for j, h1 in enumerate(comps):
                        if j == i:
                            continue                    # A1 + E7 in one E8 is not primitive
                        rest = [c for t, c in enumerate(comps) if t not in (i, j)]
                        if not minimal:
                            rest += p7 + perp_of_a1(h1)
                        out.append((name, f"E7 in {h7}, A1 in {h1}", rest))
    return out


def det4_survivors(dynkin: list[str], r: int, minimal: bool = True) -> list[tuple]:
    """The placements whose forced Φ(F) might still embed in Φ(I) ([] = d = 4 excluded)."""
    return [c for c in forced_root_systems(r, minimal) if LD.can_embed(sorted(
        c[2], key=_rank, reverse=True), list(dynkin))]


def milgram_ok(d: int, r: int) -> bool | None:
    """Signature rule (Milgram) for an even lattice of rank r and det d ∈ {5, 6, 7}; None = not
    decided here. ℤ/p with p ≡ 1 (4) has signature 0 or 4, p ≡ 3 (4) has ±2, and ℤ/2 has ±1, so
    det 5: r ≡ 0, 4; det 6 (ℤ/2 ⊕ ℤ/3): r odd; det 7: r ≡ 2, 6 (mod 8)."""
    return {5: r % 8 in (0, 4), 6: r % 2 == 1, 7: r % 8 in (2, 6)}.get(d)


# ------------------------------------------------- the survivors: saturation inside I (§3.2)

# Lower bounds for det sat_X(S_X), S_X a root subsystem of one gauge component X of I, from
# (a) a full-rank S_X has saturation X; (b) in E8, det sat(P) = det(P^⊥) ≥ the minimal even det
# of that rank (2 for rank 1, 4 for an A1²/D6^⊥); (c) A1², A3, D4, D5, D6, E6 are primitive in E7
# and E8 because their index-2 (index-3 for E6) overlattices are odd or contain new roots.
SAT_MIN = {
    (("A7",), "E8"): 2, (("A7",), "E7"): 2, (("E7",), "E8"): 2, (("E7",), "E7"): 2,
    (("D5",), "D6"): 4, (("D5",), "E7"): 4, (("D5",), "E8"): 4, (("D6",), "D6"): 4,
    (("D6",), "E7"): 4, (("D6",), "E8"): 4, (("A1", "A1"), "E7"): 4, (("A3",), "E7"): 4,
    (("D4",), "E7"): 4, (("E6",), "E7"): 3, (("E6",), "E8"): 3, (("E6",), "E6"): 3,
    (("A1", "D6"), "E8"): 2, (("A1", "D6"), "E7"): 2, (("A1", "A1", "D6"), "E8"): 1,
}
# Root systems that do not embed at all (Borel–de Siebenthal; E6 has no D6, D6 has no E-part).
NO_EMBED = {("D6", "E6"), ("E6", "D6"), ("E7", "D6"), ("A7", "D6")}


def saturation_bound(subs: list[str], hosts: list[str]) -> int | None:
    """min over placements of the components `subs` into the gauge components `hosts` of
    Π_X det sat_X(S_X), valid when the gauge root lattice R is saturated in I (then
    sat_I(S) = ⊕_X sat_X(S_X)). None if no placement exists. Raises if a needed value is not in
    SAT_MIN (the table must cover every case)."""
    best = None
    for assign in __import__("itertools").product(range(len(hosts)), repeat=len(subs)):
        if any((s, hosts[i]) in NO_EMBED for s, i in zip(subs, assign, strict=True)):
            continue
        groups: dict[int, list[str]] = {}
        for s_, i in zip(subs, assign, strict=True):
            groups.setdefault(i, []).append(s_)
        if any(sum(_rank(x) for x in g) > _rank(hosts[i]) for i, g in groups.items()):
            continue
        prod = 1
        for i, g in groups.items():
            prod *= SAT_MIN[(tuple(sorted(g)), hosts[i])]
        best = prod if best is None else min(best, prod)
    return best


# The gauge root lattice R is saturated in I for these three models (part 4: det sat = det R).
R_SATURATED = {"E8 E7 D6", "E7 E7 E7", "E8 E6 E6"}

# For a survivor whose Φ(F) is a union of whole components of U (G inside one component X₀ with
# no roots left over), F̃ = F ∩ span Φ(F) = (those components) + the glue words of U that vanish on
# X₀. The glue code has order √Π det, so at least √Π det / |X₀*/X₀| words vanish there and
# det F̃ ≤ det X₀.
HOST_DET = {"D4": 4, "D5": 4, "D6": 4, "D7": 4, "D8": 4, "D9": 4, "D10": 4, "E6": 3}


def certify_survivor(dynkin: str, r: int, surv: tuple) -> str | None:
    """A reason why this det-4 placement cannot occur inside I, or None."""
    niemeier, placement, phi = surv
    hosts = dynkin.split()
    if dynkin not in R_SATURATED:
        return None
    bound = saturation_bound(sorted(phi), hosts)
    if bound is None:
        return "Φ(F) does not embed in Φ(I)"
    rank_phi = sum(_rank(x) for x in phi)
    if rank_phi == r and bound > 4:
        return f"F ⊂ sat_I(Φ(F)), det ≥ {bound} > 4"
    x0 = placement.split(" in ")[1]
    rest = niemeier.split()
    rest.remove(x0) if x0 in rest else None
    whole = sorted(rest) == sorted(phi)           # Φ(F) = the untouched components of U
    if rank_phi < r and x0 in HOST_DET and bound > HOST_DET[x0] and whole:
        return f"det F̃ ≤ det {x0} = {HOST_DET[x0]} < det sat_I(Φ(F)) ≥ {bound}"
    if (dynkin, r, niemeier) == ("E7 E7 E7", 15, "D10 E7 E7"):
        return "exact search: no x ∈ I of norm 4 with the glue of E7² ⊕ ⟨u⟩ (e7_rank15_search)"
    return None


def e7_rank15_search() -> int:
    """E7³, rank 15, det 4 from N(D10 E7²): F = E7_a ⊕ E7_b ⊕ ⟨u⟩ + (e_a + e_b + u/2), |u|² = 4.
    Counts x ∈ I of norm 4 with |π_a x|² = |π_b x|² = 3/2 (two E7 components of I), and
    x_⊥ = x − π_a x − π_b x of norm 1 with 2x_⊥ ∈ I. 0 means no such F in I. (≈ 1 min.)"""
    import itertools

    import sympy as sp
    LD._src()
    from test_rigid_wilson_lines import _E8_PLANES
    d = LD.rigid_model_data("E8^3", *_E8_PLANES["E7 E7 E7"])
    g = d["I"]
    comps = LD.root_components_in_I("E8^3", d["model"])
    assert [c[0] for c in comps] == ["E7"] * 3
    proj = [(rows, (rows * g * rows.T).inv()) for _, rows in comps]
    found = 0
    for v in LD.short_vectors_by_norm(g, 4).get(4, []):
        x = sp.Matrix([v])
        parts = [((x * g * rows.T) * gi) * rows for rows, gi in proj]
        norms = [(p * g * p.T)[0] for p in parts]
        for a, b in itertools.combinations(range(3), 2):
            if norms[a] == norms[b] == sp.Rational(3, 2):
                xp = x - parts[a] - parts[b]
                if (xp * g * xp.T)[0] == 1 and all(t.is_integer for t in 2 * xp):
                    found += 1
    return found


# The open (model, rank) pairs of part 5/6 with their hull (rank, det) vertices.
OPEN = {
    "E8 E7 D6": ([(0, 1), (8, 1), (15, 2), (21, 8), (22, 12)], [19, 20]),
    "E7 E7 E7": ([(0, 1), (21, 8), (22, 12)], [15, 16, 17, 18, 19, 20]),
    "E8 E6 E6": ([(0, 1), (8, 1), (22, 12)], [16, 17, 18, 19, 20]),
    "E6 D5 A4 A4": ([(0, 1), (22, 12)], [13, 14, 15, 16, 17, 18, 19, 20]),
}


def threshold(hull, r: int) -> float:
    for (r1, d1), (r2, d2) in zip(hull, hull[1:], strict=False):
        if r1 <= r <= r2:
            return math.exp(math.log(d1) + (math.log(d2) - math.log(d1)) * (r - r1) / (r2 - r1))
    raise ValueError(r)


def remaining(dynkin: str, hull, r: int) -> list[int]:
    """Determinants still open at rank r after part 5 (d ≤ 3), part 6 (E6³ at rank 18), the E7³
    analogue (part 7 §3.3), det 4 (this file, with the certificates) and Milgram (d = 5, 6, 7)."""
    left = LD.small_det_certificate(dynkin.split(), r, threshold(hull, r))
    out = []
    for d in left:
        if d == 3 and r == 18 and dynkin in ("E8 E6 E6", "E7 E7 E7"):
            continue                    # the saturation of E6³ has det 27 (part 6 §4, part 7 §3)
        if d == 4 and all(certify_survivor(dynkin, r, s) for s in
                          det4_survivors(dynkin.split(), r, minimal=False)):
            continue
        if milgram_ok(d, r) is False:
            continue
        out.append(d)
    return out


def main() -> None:
    for dynkin, (hull, ranks) in OPEN.items():
        for r in ranks:
            surv = det4_survivors(dynkin.split(), r)
            surv_full = det4_survivors(dynkin.split(), r, minimal=False)
            print(f"{dynkin:<12} r={r:>2} T={threshold(hull, r):5.2f} det-4 placements "
                  f"{len(forced_root_systems(r))}, surviving {len(surv)} (with orthogonal roots:"
                  f" {len(surv_full)}); still open d = {remaining(dynkin, hull, r)}")
            for sv in surv_full:
                print("      ", sv, "->", certify_survivor(dynkin, r, sv))
    if "--e7" in sys.argv:
        print("E7^3 rank 15 search:", e7_rank15_search(), "candidates")


if __name__ == "__main__":
    main()
