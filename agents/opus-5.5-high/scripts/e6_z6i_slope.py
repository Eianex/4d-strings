"""Steepest free neutral direction made of fields with one H-momentum r (task z6i-stability).

If every field of a free direction (e6_z6i_free) has the same r, the D-term part of the masses,
sum_i r_i D_i.q, adds up to zero with the charges. The slope is then the mean of the smooth masses
alone, sum w mu / sum w, without any D_i.
`rule`      the slope with the masses of the counting rule (e6_z6i_rule), for each r.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE rule OUT ROW ...
"""

import json
import sys
from pathlib import Path

import e6_z6i_free as fr
import e6_z6i_rank as rk
import e6_z6i_rule as ru
import e6_z6i_su4 as su
import numpy as np


def neutral(c):
    """(chiral scalars, indices of the neutral ones in the first frame)."""
    a, b, t, f = rk.frames(c.m, c.roots)[0][0]
    y = f - (4 * a + 2 * b) / 3 - t
    s = fr.chiral(c.m)
    return s, np.flatnonzero(np.abs(s["q"] @ np.stack([a, b, t, y], 1)).max(1) < 1e-4)


def rays(c, value):
    """{r: (slope, [(weight, q, value)])}; value(q, r) -> mass."""
    s, sel = neutral(c)
    mult = fr.multiplets(s["q"], c.roots)[sel]
    cub = fr.cubics(s, sel)
    out = {}
    for r in np.unique(np.round(s["r"][sel], 4), axis=0):
        on = np.flatnonzero(np.abs(s["r"][sel] - r).max(1) < 1e-3)
        q = s["q"][sel[on]]
        # one state for each charge: the others have the same couplings here
        _, u = np.unique(np.round(q, 4), axis=0, return_index=True)
        on, q = on[u], q[u]
        v = np.array([value(x, s["r"][sel[on[0]]]) for x in q])
        back = {int(i): j for j, i in enumerate(on)}
        cb = {tuple(back[i] for i in t) for t in cub if all(i in back for i in t)}
        x, _ = fr.ray(q, mult[on], cb, cost=v)
        if x is not None:
            k = np.flatnonzero(x)
            out[tuple(np.round(r, 3).tolist())] = (float(x @ v), [
                (round(float(x[i]), 4), q[i].round(6).tolist(), round(float(v[i]), 2)) for i in k])
    return out


def main(out, rows):
    w, res = np.array(json.loads((ru.TMP / "rule.json").read_text())), {}
    for i in rows:
        c = ru.Counter(su.row_of(f"Y{i}"))
        res[i] = {}
        for r, (x, f) in rays(c, lambda q, r, c=c: float(np.dot([*c(q, r), 1.], w))).items():
            res[i][str(r)] = [round(x, 2), f]
            print(i, r, round(x, 2), [(a, b) for a, _, b in f], flush=True)
        Path(out).write_text(json.dumps(res))


if __name__ == "__main__":
    main(sys.argv[2], [int(x) for x in sys.argv[3:]])
