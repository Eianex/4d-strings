"""Vacuum V of S5c: orders (number of vevs) of the terms that decide the high-scale picture.

D-d^c and H_u-L masses (they shift the gauge couplings), L H_u N and N N (neutrino masses), from
the selection rules of e6_model_s5.py. Writes data/e6_high_scale_vacuum.json (-1 = never).
`split` turns them into masses (g_st / sqrt(alpha')) c t^n, c random with modulus 1/2 to 3/2,
t = growth x g_st x vev, and returns their effect on 1/alpha_a (one loop).
The coefficients are NOT computed.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics
     python FILE ORB5.pkl FIELDS.pkl HAM.pkl       (caches of e6_top_s5c.py; 1 minute)
"""

import json
import pickle
import sys
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_high_scale_vacuum.json"
D_PAIR, L_PAIR = np.array([2 / 5, 0, 1]), np.array([3 / 5, 1, 0])


def orders(args):
    import e6_model_s5 as s5
    import e6_susy_shifts as ss
    st = ss.Start(args[0])
    data = pickle.loads(Path(args[1]).read_bytes())["S5c"]
    ham = pickle.loads(Path(args[2]).read_bytes())
    ham = next(v[1] for k, v in ham.items() if k[0] == "S5c")
    p = s5.Point(st, "S5c", data, ham)
    find = {(x.a, tuple(x.q), x.d): x for x in p.fields}
    on, mod = ([find[a, tuple(q), tuple(d)] for a, q, d in s5.VEVS[k]] for k in ("on", "modulus"))
    v = s5.Vacuum(p, on, mod)
    groups = s5.matter(p)[0]
    hu, lep = groups["Hu L"]
    at = {id(x): i for i, x in enumerate(p.fields)}

    def table(a, b):
        return [[-1 if (z := v.rules.order(x, y)) is None else int(z) for y in b] for x in a]
    n = [x for x in v.neutral if all(x is not y for y in on)]
    out = {"D d": table(*groups["D d"]), "Hu L": table(hu, lep), "N N": table(n, n),
           "Hu": [[at[id(x)], x.a] for x in hu], "L": [[at[id(x)], x.a] for x in lep],
           "N": [[at[id(x)], x.a, x.b] for x in n]}
    light = next(x for x in hu if x.a == 2)
    out["L Hu N, light Hu"] = [[-1 if (z := v.rules.order(x, light, y)) is None else int(z)
                                for y in n] for x in lep]
    return out


def split(o, t, g, ms, rng):
    """(masses D, masses L, shift of (1/alpha_1, 1/alpha_2, 1/alpha_3) at M_s)."""
    unit = g * g * 2.435e18 / 2
    mass = []
    for k in ("D d", "Hu L"):
        a = np.array(o[k])
        c = rng.uniform(.5, 1.5, a.shape) * rng.choice([-1, 1], a.shape)
        s = np.linalg.svd(np.where(a >= 0, c * t ** np.maximum(a, 0.), 0))[1]
        mass.append(unit * s[s > 1e-12])
    d, h = (np.log(np.maximum(ms / m, 1.)).sum() for m in mass)      # those below M_s only
    return mass[0], mass[1], -(d * D_PAIR + h * L_PAIR) / (2 * np.pi)


if __name__ == "__main__":
    res = orders(sys.argv[1:])
    DATA.write_text(json.dumps(res) + "\n")
    for key in ("D d", "Hu L", "L Hu N, light Hu"):
        print(key)
        print(np.array(res[key]))
    print(res["N"])
    print(np.array(res["N N"]))
    gen = np.random.default_rng(1)
    for x in (.25, .35, .45):
        s = np.array([split(res, x, 1.65, 8.7e17, gen)[2] for _ in range(300)])
        low = [np.sort(y)[:4] for y in split(res, x, 1.65, 8.7e17, gen)[:2]]
        print(x, s.mean(0), s.std(0), low)
