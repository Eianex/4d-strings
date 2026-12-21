"""D-term obstruction and optimal partial D-flat support on #804's charge table."""

from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations

import sympy as sp

from strings4d import e6_three_three_one as e


def partitions(items):
    """Unordered partitions of nine indices into three triples."""
    if not items:
        yield ()
        return
    a, *r = items
    for u, v in combinations(r, 2):
        group = (a, u, v)
        for rest in partitions([i for i in r if i not in group]):
            yield (group, *rest)


def spectrum(t, witness):
    c, w, y = witness
    f = 3 - c - w
    neutral = []
    weak = Counter()
    for sec, rep, q in e.multiplets(t):
        if rep[c] != 1:
            continue
        for d2, yw in e._weak_parts(rep[w]):
            if d2 != 1 or e.dot(q, y) + yw:
                continue
            if yw:
                weak[(sec, rep[w], 6 * yw)] += abs(rep[f])
            else:
                neutral.append((sec, rep[f], q))
    assert weak == {("theta1", -3, 2): 6}
    fam = [q for sec, rep, q in neutral if sec == "theta1" and rep == -3]
    assert fam == t["antitriplets"][f] and len(fam) == 9
    assert Counter(rep for _, rep, _ in neutral) == {1: 20, -3: 9, 8: 2}
    assert all(not any(q) for _, rep, q in neutral if rep == 8)
    singlets = [(sec, q) for sec, rep, q in neutral if rep == 1 and sec not in ("theta3", "plane3")]
    # Exclude only the T8-neutral directions in nontrivial weak
    # adjoints when finding pure G-singlets; their abelian q is zero.
    all_singlets = [
        (sec, q) for sec, rep, q in e.multiplets(t) if rep == (1, 1, 1) and not e.dot(q, y)
    ]
    assert len(all_singlets) == 18 and all(s in all_singlets for s in singlets)
    return fam, all_singlets


def witness_support(fam, singlets):
    Q = sp.Matrix(fam)
    assert Q.rank() == 6 and not any(e.add(*fam))
    assert sp.Matrix(fam + [q for _, q in singlets]).rank() == 7
    dual = Q.nullspace()
    v = next(r for r in dual if any((sp.Matrix([q]) * r)[0] for _, q in singlets))
    extra = [(sec, q, (sp.Matrix([q]) * v)[0]) for sec, q in singlets]
    charged = [(sec, q, p) for sec, q, p in extra if p]
    assert len(charged) == 2 and all(sec == "plane2" for sec, _, _ in charged)
    assert charged[0][2] == -charged[1][2]
    rhs = -sp.Matrix(e.add(*(q for _, q, _ in charged)))
    assert Q.T.row_join(rhs).rank() == 6
    for groups in partitions(list(range(9))):
        g1, g2, g3 = [sp.Matrix(e.add(*(fam[i] for i in g))) for g in groups]
        assert g1 + g2 + g3 == sp.zeros(12, 1)
        # Work with equal squared magnitudes within each triple. Each
        # triple has a whole orthonormal basis of family orientations.
        for weights in ((1, 1, 2), (1, 2, 1), (2, 1, 1)):
            if (
                sum((a * b for a, b in zip(weights, (g1, g2, g3), strict=True)), sp.zeros(12, 1))
                == rhs
            ):
                return groups, weights, tuple(q for _, q, _ in charged)
    raise AssertionError("No exact partial D-flat support")


def check_frame(weights):
    """Three bases with nonzero overlaps give zero SU(3) D and no locking."""
    z = (-1 + sp.sqrt(3) * sp.I) / 2
    fourier = sp.Matrix(3, 3, lambda i, j: z ** (i * j)) / sp.sqrt(3)
    assert (fourier * fourier.conjugate().T).applyfunc(sp.simplify) == sp.eye(3)
    assert all(v != 0 for v in fourier)
    frames = (sp.eye(3), fourier, sp.eye(3))
    D = sum((w * F * F.conjugate().T for w, F in zip(weights, frames, strict=True)), sp.zeros(3))
    assert D.applyfunc(sp.simplify) == sum(weights) * sp.eye(3)


def leading_f_screen(t, fam):
    # External theta^3 singlets can have F sources from a baryon of
    # three theta^1 anti-family fields. These are selection rules only.
    zero_triples = []
    candidates = []
    for inds in combinations(range(9), 3):
        q = e.add(*(fam[i] for i in inds))
        if q == e.ZERO:
            zero_triples.append(inds)
        for j, sing in enumerate(t["theta3_singlets"]):
            if e.add(q, sing) == e.ZERO:
                candidates.append((inds, j))
    assert len(zero_triples) == 3 and sorted(i for zz in zero_triples for i in zz) == list(range(9))
    assert len(candidates) == 12
    assert e.h_momentum_ok([e.R_THETA1] * 3 + [e.R_THETA3])
    return len(zero_triples), len(candidates)


def embeddings():
    # A color homomorphism has one or more full SU(3) projections.
    # A weak homomorphism has on each other factor 0, regular (2+1)
    # or principal (3). The following restriction of the only chiral
    # product T tests whether exotic colored weak irreps are unavoidable.
    slots = {0: (1, 1, 1), 1: (1, 2), 2: (3,)}
    for a, b in ((0, 1), (1, 0), (0, 2), (2, 0), (1, 1), (1, 2), (2, 1), (2, 2)):
        dims = Counter(
            d for x in slots[a] for y in slots[b] for d in range(abs(x - y) + 1, x + y, 2)
        )
        if (a, b) in ((0, 1), (1, 0)):
            assert dims == {1: 3, 2: 3}
        else:
            assert any(r >= 3 for r in dims)
    # With diagonal color over two factors, 3⊗3 splits as 6+bar3
    # and 3⊗bar3 as 8+1. The exotic color rep is still nontrivially
    # charged under any weak action on the third. Diagonal over all
    # three factors leaves no simple weak centralizer.


def run():
    embeddings()
    totals = Counter()
    seen_weights = set()
    for shift, t in e.load().items():
        assert e.census_ok(t)
        assert e.gauge_anomalies(t)["abelian_cubic_nonzero"] == 0
        for witness in t["witnesses"]:
            assert e.k_y(t, witness) == Fr(10, 3)
            assert e.chiral_index(e.sm_content(t, witness)) == {k: 3 for k in e.ONE_FAMILY}
            fam, singlets = spectrum(t, witness)
            groups, weights, ext = witness_support(fam, singlets)
            assert not any(
                e.add(
                    *(
                        tuple(w * x for x in fam[i])
                        for g, w in zip(groups, weights, strict=True)
                        for i in g
                    ),
                    *ext,
                )
            )
            assert sp.Matrix(fam + list(ext)).rank() == 7
            if weights not in seen_weights:
                check_frame(weights)
                seen_weights.add(weights)
            a, b = leading_f_screen(t, fam)
            totals[(len(fam), len(singlets), len(ext), max(weights), a, b)] += 1
        print(shift, len(t["witnesses"]), "witnesses checked", flush=True)
    print(
        "family, singlets, extra support, largest squared magnitude, adjoint, singlet screens",
        sorted(totals.items()),
    )
    assert totals == {(9, 18, 2, 2, 3, 12): 144}


if __name__ == "__main__":
    run()
