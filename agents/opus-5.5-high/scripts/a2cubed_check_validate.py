# ruff: noqa: E501
"""Control of a2cubed_check_engine.py on Z3 x Z6 A row 6 (stored fields of z3xz6-check).

Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE z3xz6_check_fields.json
"""

import json
import sys
import time
from collections import Counter

import numpy as np
from a2cubed_check_engine import Model, e6_right
from a2cubed_check_left import FLIP, Left, cartan, closest, memory

E6 = cartan("6")


def block2():
    """Simple roots (4 x 6) of the A2 + A2 orthogonal to the space-time A2 (nodes 2 and 4) in E6."""
    x = closest(E6.astype(float), np.zeros(6), 2.0)
    x = x[np.abs(np.einsum("ni,ij,nj->n", x, E6, x) - 2) < 1e-6]
    o = x[np.abs(x @ E6[:, [1, 3]]).max(1) < 1e-6]
    assert len(o) == 12
    a = o[0]
    b = next(y for y in o if y @ E6 @ a == -1)
    p = np.array([a, b])
    rest = o[np.abs(o @ E6 @ p.T).max(1) < 1e-6]
    c = rest[0]
    return np.vstack([p, c, next(y for y in rest if y @ E6 @ c == -1)]), x


def coords(s, v):
    c = np.linalg.solve(s @ E6 @ s.T, s @ E6 @ np.asarray(v, float))
    assert np.abs(c @ s - v).max() < 1e-7
    return c


def model(d, torsion, lift):
    s, roots = block2()
    om = np.array([4, 3, 5, 6, 4, 2]) / 3
    v = next(y for y in [om, *(om + roots)] if np.abs(y @ E6[:, [1, 3]]).max() < 1e-6)
    c = np.round(3 * coords(s, v)).astype(int)
    pair = np.array([2 * c[0], 2 * c[2]]) % 3
    # tetracode words (w0, w1, w2, w3) -> blocks 0, 1, 3 and the two A2 of block 2
    code = [[w[0], w[1], w[3], *(w[2] * pair % 3)] for w in ([1, 0, 1, 1], [0, 1, 1, 2])]
    left = Left("66622", code, [1, 0, 2, 3, 4], [1, 1, -1, 1, 1])
    assert left.det == 3
    k = np.linalg.inv(E6[np.ix_([1, 3], [1, 3])])
    y = next(y for y in roots if (y @ E6[:, [1, 3]]).any() and abs(y @ E6 @ s[0]) == 1)
    q = y.copy()
    q[[1, 3]] -= (y @ E6[:, [1, 3]]) @ k
    R = np.zeros((1, 22))
    R[0, 18:] = coords(s, q)

    def conv(x):
        x = np.array(x) / 216
        return np.concatenate([x[:12], x[18:], coords(s, x[12:18])])

    h, sh = conv(d["216 h"]), conv(d["216 s"])
    return Model(left, e6_right(), R, h + lift * R[0], sh, torsion), s


def main(path):
    a6 = json.load(open(path, encoding="utf8"))["A6"]
    want = Counter(tuple(f["charge"]) for f in a6["fields"])
    print("stored components", sum(want.values()), FLIP["6"])
    for lift in range(3):
        for t in range(3):
            t0 = time.time()
            m, s = model(a6["definition"], t, lift)
            got, tot = Counter(), Counter()
            for _g, (st, gr) in m.spectrum().items():
                for (q, r), n in st.items():
                    tot[r[0]] += n
                    if r[0] == -3:
                        x = np.array(q)
                        b = x[18:] @ s
                        key = [*x[:6], *np.round(b).astype(int), *x[12:18]]
                        got[tuple(int(v) for v in key)] += n
                for (_, r), n in gr.items():
                    tot["grav", r[0]] += n
            conj = Counter({tuple(-v for v in k): n for k, n in got.items()})
            zero = (0,) * 18
            # gauginos (left-handed, charge = root or zero) are not in the stored list of chiral fields
            diff = [sum(abs(c[k] - want[k]) for k in {*c, *want}) for c in (got, conj)]
            print(
                lift,
                t,
                m.info,
                "d",
                m.d,
                "r",
                m.lat.r,
                "left-handed",
                sum(got.values()),
                "neutral",
                got[zero],
                dict(tot),
                "difference with stored chiral",
                diff,
                f"{time.time() - t0:.1f} s {memory():.0f} MB",
                flush=True,
            )
            if lift == t == 0:
                print("tachyon levels", m.tachyons())


if __name__ == "__main__":
    main(sys.argv[1])
