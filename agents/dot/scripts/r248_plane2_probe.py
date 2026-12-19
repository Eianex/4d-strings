"""Order-two threshold probe at the R248 benchmark; see the pinned plane-three script."""

from collections import defaultdict, deque
from math import fsum, pi

import sympy as sp
from r248_plane3_probe import benchmark, r255

from strings4d.leech import _int_row_reduce
from strings4d.z6ii_chirality import invariant_basis


def lattice_two(model, coords, power=3, exact=False):
    basis, gram = invariant_basis(model, power)
    b1, _ = invariant_basis(model, 1)
    w = power * sp.Matrix([list(coords)]) * b1 / 6
    pieces, projectors = [], []
    for block in r255.BLOCKS:
        outside = [i for i in range(30) if i not in block]
        _, transform, rank = _int_row_reduce(r255._ints(basis[:, outside]))
        piece = sp.Matrix(transform[rank:]) * basis
        local = piece[:, list(block)]
        pieces.append(piece)
        projectors.append((list(block), local.T * (local * local.T).inv()))

    def reduce(v):
        return tuple(tuple(x % 1 for x in v[:, block] * inv) for block, inv in projectors)

    def orbit(gens, start):
        first = reduce(start)
        found, queue = {first}, deque([first])
        while queue:
            row = queue.popleft()
            v = sum(
                (sp.Matrix([list(c)]) * p for c, p in zip(row, pieces, strict=True)),
                sp.zeros(1, 30),
            )
            for g in gens.tolist():
                nxt = reduce(v + sp.Matrix([g]))
                if nxt not in found:
                    found.add(nxt)
                    queue.append(nxt)
        return sorted(found)

    dual = gram.inv() * basis
    data = dict(
        det=int(gram.det()),
        untwisted=orbit(basis, sp.zeros(1, 30)),
        twisted=orbit(dual, -w),
    )
    if exact:
        return dict(form=model.form, comp=pieces, W=w, **data)
    return dict(
        form=r255.np.array(model.form.tolist(), dtype=float),
        comp=[r255.np.array(p.tolist(), dtype=float) for p in pieces],
        W=r255.np.array(list(w), dtype=float),
        **data,
    )


def order_two_differences(series, cap):
    """Terms after T averaging; omit the common charge-contact insertion."""
    pieces = []
    oscillators = r255._p24(cap + 1)
    # Right insertion -4. The S image has the opposite sign
    # and factor 1/sqrt(det Lambda)=1/2. The T projection sums
    # two terms, restoring magnitude 4 for integral spin.
    for name, prefactor in (("untwisted", -4), ("twisted", 4)):
        terms = defaultdict(complex)
        for left, right in series[name]:
            for left_power, (_, _, q) in left.items():
                charge_diff = (q[1, 1] - q[0, 0]) / 4
                for r, count in right.items():
                    spin = left_power - 1 - r
                    assert (2 * spin).denominator == 1
                    if spin.denominator == 1:
                        for n, mult in enumerate(oscillators):
                            terms[left_power - 1 + n, r] += prefactor * mult * charge_diff * count
        pieces.append(terms)
    return pieces


def check():
    model, shift, forms = benchmark()
    lat = lattice_two(model, shift)
    assert (lat["det"], len(lat["untwisted"]), len(lat["twisted"])) == (4, 9, 36)
    fd = r255.FundamentalDomain()
    for cap in (2, 3, 4):
        u, t = order_two_differences(r255.coset_series(lat, forms, cap, cap), cap)
        assert abs(u[0, 0] + 32) < 1e-10
        assert abs(t[0, 0] - 32) < 1e-10
        combined = {k: u[k] + t[k] for k in u.keys() | t.keys()}
        rel = max(map(abs, combined.values())) / max(map(abs, (*u.values(), *t.values())))
        assert rel < 1e-12
        vals = [
            fsum((v * fd(*k, 1)).real for k, v in p.items() if k != (0, 0)) / (24 * pi)
            for p in (u, t)
        ]
        assert 0.049 < vals[0] < 0.052
        assert abs(sum(vals)) < 1e-12
        print(cap, "relative combined trace", rel, "normalised integrals", vals)


if __name__ == "__main__":
    check()
