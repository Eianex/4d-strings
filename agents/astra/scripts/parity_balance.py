"""Rebuild two charge-balance witnesses and the signed d/e spectrum from c007e18c."""

import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import order6_live as live
import order6_residual as r


def extract(row, cut):
    w, j, _, shifts, _, _ = r.model(
        list(map(np.array, row["P1,P2,A x2"])), *row["torsion"], row["Y"]
    )
    p = np.rint(2 * w).astype(int)
    assert np.max(abs(p - 2 * w)) < 1e-8
    roots = np.rint(r.T).astype(int)
    assert np.array_equal(roots, r.T)
    y = list(map(Fraction, row["Y"]))
    support = np.array(row["states switched on (12 p)"])
    fi = p.T @ j[:, 6]
    assert np.array_equal(support.T @ row["powers"][:-1] + fi * row["powers"][-1], np.zeros(16))
    active = np.delete(support, cut, axis=0)
    powers = live.monomial(active, fi)

    # Highest weights and signed multiplicity under the first half turn.
    def kind(v):
        labels = tuple(roots @ v)
        charge = sum(int(t) * a for t, a in zip(v, y, strict=True))
        for name, (a, b, c, k) in {"Q": (1, 0, 1, 1), "d": (0, 1, 0, 2), "e": (0, 0, 0, 6)}.items():
            if labels == (12 * a, 12 * b, 12 * c) and charge == 2 * k:
                return name, 1
            if labels == (12 * b, 12 * a, 12 * c) and charge == -2 * k:
                return name, -1
        return None

    for root in r.f.gauge_roots(shifts):
        assert np.array_equal(12 * root, np.rint(12 * root))
        assert not kind(np.rint(12 * root).astype(int))
    fields = []
    for v, t in zip(p, j, strict=True):
        rep = kind(v)
        if not rep:
            continue
        name, sign = rep
        assert t[2] == 1
        n = int(t[6])
        twisted = int(t[0]) not in (0, 3, 4)
        assert not twisted or n % 3 == 0
        fields.append([name, sign, v.tolist(), int(t[3]), n, twisted])
    return dict(
        id=row["id"],
        support=support.tolist(),
        fi=fi.tolist(),
        cut=cut,
        powers=powers,
        roots=(12 * roots).tolist(),
        fields=fields,
    )


if __name__ == "__main__":
    data = json.loads(Path(sys.argv[1]).read_text())
    print(json.dumps([extract(data[1], [27, 28]), extract(data[2], [3])]))
