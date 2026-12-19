"""The hypercharge price: exact minimum of k_Y = 2|Y|^2 under linear charge conditions (R580-R582).

Seat C of the #529 debate (opus-5.5-high, 2026-12-16). Note: notes/price-budget.md.

Setting. Y = sum_j c_j u_j lives in the span of a basis u_j of the Cartan directions it may use
(orthogonal to the roots of colour and weak SU(2), and to the anomalous U(1)), with Gram matrix
G_jk = u_j . u_k. A state of left momentum p has Y-charge p . Y = sum_j c_j (p . u_j) = f . c,
where f is its charge row. If states s = 1..m must carry the charges q_s (A c = q, A the rows f_s),
the cheapest hypercharge has

    price = min { 2 c^T G c : A c = q } = 2 q^T H^+ q,      H = A G^{-1} A^T,

and H_st = p_s|| . p_t|| is the Gram matrix of the momenta projected onto the allowed Cartan
directions. So the price depends only on H and q.

Three elementary facts used in the note:

* Monotonicity (R580): adding conditions (more states with fixed charge, or vevs mu with
  mu . Y = 0 so that Y survives the vacuum) can only raise the price: the minimum is taken over
  a smaller affine set.
* Single-state floor (R581): by Cauchy-Schwarz y^2 = (p|| . Y)^2 <= |p|||^2 |Y|^2, so
  k_Y >= 2 y^2 / |p|||^2. A massless state has p^2 <= 2 (less in twisted sectors), and the part
  of p along colour and weak roots is the weight of its colour and SU(2) representation
  (norm 2/3 for a triplet, 1/2 for a doublet), which Y cannot see. Hence |p|||^2 <= 2 - 2/3 - 1/2
  for Q and so on.
* Moment bound (R581): for any weights w, price >= 2 (w . q)^2 / (w^T H w) (Cauchy-Schwarz in
  the H inner product); w = H^+ q gives equality.
"""

from __future__ import annotations

from collections.abc import Sequence
from fractions import Fraction

Fr = Fraction

# norms of the highest weights the hypercharge cannot see (roots have norm 2)
COLOUR_NORM = {"1": Fr(0), "3": Fr(2, 3)}
WEAK_NORM = {"1": Fr(0), "2": Fr(1, 2)}
# (colour, weak, |Y|) of the SM states, Y in the convention Q = T3 + Y
SM_STATES = {
    "Q": ("3", "2", Fr(1, 6)),
    "u^c": ("3", "1", Fr(2, 3)),
    "d^c": ("3", "1", Fr(1, 3)),
    "L": ("1", "2", Fr(1, 2)),
    "e^c": ("1", "1", Fr(1)),
}


def _solve(m: list[list[Fr]], b: list[Fr]) -> list[Fr] | None:
    """One exact solution x of m x = b (any, free variables set to 0), None if inconsistent."""
    n, k = len(m), len(m[0]) if m else 0
    rows = [list(r) + [bi] for r, bi in zip(m, b, strict=True)]
    piv: list[int] = []
    r = 0
    for col in range(k):
        p = next((i for i in range(r, n) if rows[i][col] != 0), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        inv = 1 / rows[r][col]
        rows[r] = [v * inv for v in rows[r]]
        for i in range(n):
            if i != r and rows[i][col] != 0:
                f = rows[i][col]
                rows[i] = [a - f * c for a, c in zip(rows[i], rows[r], strict=True)]
        piv.append(col)
        r += 1
        if r == n:
            break
    if any(all(v == 0 for v in row[:-1]) and row[-1] != 0 for row in rows):
        return None
    x = [Fr(0)] * k
    for i, col in enumerate(piv):
        x[col] = rows[i][-1]
    return x


def inverse(g: Sequence[Sequence]) -> list[list[Fr]]:
    """Exact inverse of a nonsingular square rational matrix."""
    n = len(g)
    cols = [_solve([[Fr(v) for v in r] for r in g], [Fr(int(i == j)) for i in range(n)])
            for j in range(n)]
    if any(c is None for c in cols):
        raise ValueError("singular matrix")
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def projected_gram(rows: Sequence[Sequence], gram: Sequence[Sequence]) -> list[list[Fr]]:
    """H = A G^{-1} A^T: the Gram matrix of the momenta projected on the allowed directions."""
    gi = inverse(gram)
    a = [[Fr(v) for v in r] for r in rows]
    agi = [[sum((ai[k] * gi[k][j] for k in range(len(gi))), Fr(0)) for j in range(len(gi))]
           for ai in a]
    return [[sum((x * y for x, y in zip(r, s, strict=True)), Fr(0)) for s in a] for r in agi]


def price_from_h(h: Sequence[Sequence], q: Sequence) -> Fr | None:
    """2 q^T H^+ q, i.e. min 2|Y|^2 over hypercharges giving the charges q; None if no Y does.

    Since H is positive semidefinite, any solution l of H l = q gives q^T H^+ q = l . q."""
    hq = [[Fr(v) for v in r] for r in h]
    qq = [Fr(v) for v in q]
    if not qq:
        return Fr(0)
    lam = _solve(hq, qq)
    if lam is None:
        return None
    return 2 * sum((a * b for a, b in zip(lam, qq, strict=True)), Fr(0))


def price(rows: Sequence[Sequence], gram: Sequence[Sequence], q: Sequence,
          zero_rows: Sequence[Sequence] = ()) -> Fr | None:
    """min 2 c^T G c subject to rows . c = q and zero_rows . c = 0 (vevs Y must not see)."""
    allrows = list(rows) + list(zero_rows)
    allq = list(q) + [0] * len(zero_rows)
    return price_from_h(projected_gram(allrows, gram), allq)


def moment_bound(h: Sequence[Sequence], q: Sequence, w: Sequence | None = None) -> Fr:
    """Cauchy-Schwarz lower bound 2 (w.q)^2 / (w^T H w) on the price (w = q by default)."""
    w = [Fr(v) for v in (q if w is None else w)]
    num = sum((a * Fr(b) for a, b in zip(w, q, strict=True)), Fr(0)) ** 2
    den = sum((w[i] * Fr(h[i][j]) * w[j] for i in range(len(w)) for j in range(len(w))),
              Fr(0))
    if den == 0:   # then w is orthogonal to the range of H, so w.q = 0 whenever some Y exists
        return Fr(0)
    return 2 * num / den


def state_floor(name: str, budget: Fr | int = 2) -> Fr:
    """k_Y >= 2 y^2 / (budget - colour norm - weak norm) for one SM state.

    budget = largest p^2: 2 without vacuum energy, 2(1 - E) in a twisted sector."""
    c, w, y = SM_STATES[name]
    room = Fr(budget) - COLOUR_NORM[c] - WEAK_NORM[w]
    return 2 * y * y / room


def equal_charge_bound(n: int, y: Fr, norm: Fr, overlap: Fr) -> Fr:
    """Moment bound for n states of the same charge y, projected norms <= norm and pairwise
    overlaps <= overlap: price >= 2 n^2 y^2 / (n norm + n (n - 1) overlap)."""
    return 2 * n * n * y * y / (n * norm + n * (n - 1) * overlap)
