"""Extract the first-plane spectator test from the pinned order6 snapshot.

Run with the order6 scripts on PYTHONPATH, passing order6_live.json.
"""

import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import order6_residual as r


def extract(row):
    w, j, _, _, _, _ = r.model(list(map(np.array, row["P1,P2,A x2"])), *row["torsion"], row["Y"])
    p = np.rint(2 * w).astype(int)
    assert np.max(abs(p - 2 * w)) < 1e-8
    support = row["states switched on (12 p)"]
    spectator = []
    for i, weight in enumerate(support):
        states = j[(p == weight).all(axis=1)]
        assert len(states) and set(states[:, 2]) == {1}
        if set(states[:, 0]) <= {0, 3, 4}:
            # Sectors U,(0,1),(0,2). All states of a weight must agree.
            assert len(set(states[:, 3])) == 1 and states[0, 3] in (0, 3)
            spectator.append([i, int(states[0, 3] // 3), weight])
    y = list(map(Fraction, row["Y"]))
    roots = np.rint(r.T).astype(int)
    assert np.array_equal(roots, r.T)
    q = []
    bar = []
    for weight, info in zip(p, j, strict=True):
        labels = tuple(roots @ weight)
        if labels not in [(12, 0, 12), (0, 12, 12)]:
            continue
        sign = 1 if labels == (12, 0, 12) else -1
        if sum(int(v) * a for v, a in zip(weight, y, strict=True)) != 2 * sign:
            continue
        assert info[2] == 1
        (q if sign == 1 else bar).append([int(info[0]), int(info[6])])
    return dict(id=row["id"], Q=q, bar=bar, spectators=spectator)


if __name__ == "__main__":
    data = Path(sys.argv[1]).read_bytes()
    assert (
        hashlib.sha256(data).hexdigest()
        == "c963a580eab4835ec6f5a62110cd3743e24918c1e1e64456fdd43282ed98f718"
    )
    print(json.dumps([extract(row) for row in json.loads(data)]))
