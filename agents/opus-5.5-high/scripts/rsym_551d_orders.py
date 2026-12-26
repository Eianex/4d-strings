# ruff: noqa: E501
"""551D40AD725A, character 39 (task 551d-rsym): on a support, the least number of vevs of every entry of the pair masses and Yukawas by the rules G, S, H, P
(exponents <= 40, beyond the table), and the ranks that this allows: pattern ranks with random numbers in the allowed entries (upper bounds: relations between entries only lower them).
orders X.pkl SUPPORTS.json INDEX OUT.json      SUPPORTS: a list of rows with "on", or a dict with "found"
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE orders ...
"""

import json
import sys

import numpy as np
import rsym_551d as rs
import rsym_551d_sample as sm
import structure_551d as st


def orders(path, supports, index, out):
    lb = rs.Labels(path)
    f = json.load(open(supports))
    on = lb.mask((f["found"] if isinstance(f, dict) else f)[int(index)]["on"])
    d, ms, gen = lb.d, st.Masses(lb.d), sm.Generic(lb)
    c, tw = st.content(d)
    ru = st.Rules(c, d["ids"])
    want = {nm: min(len(r), len(q)) - (nm == "Higgs") for nm, (t, r, q) in ms.bl.items()}
    res = {"on": [lb.keys[i] for i in np.flatnonzero(on)], "fields on": int(on.sum()), "pair blocks to 8 vevs": {nm: [ms.rank(nm, on, 8), want[nm]] for nm in ms.bl}, "generic numbers to 8 (7) vevs, two controls": [gen.numbers(on, 1), gen.numbers(on, 2)]}
    print(json.dumps(res["pair blocks to 8 vevs"]), json.dumps(res["generic numbers to 8 (7) vevs, two controls"][0]), flush=True)
    full = {}
    for name in ("Md", "yu", "yd", "ye"):
        lg, ent = st.entries(d, c, tw, name)
        a = np.full(d["shape"][name], 99)
        for e in ent:
            k = ru.solve([lg[i][j] for i, j in enumerate(e)], [], 1, False, on)[0]
            a[e] = 99 if k is None else k
        full[name] = a
        res[f"{name}: least number of vevs by G, S, H, P (99 = none with exponents <= 40)"] = a.tolist()
        print(name, "entries", a.size, "allowed", int((a < 99).sum()), "degrees", sorted(set(a[a < 99].tolist())), flush=True)
    _, r, q = ms.bl["d even"]
    b = full["Md"][np.ix_(r, q)]
    rng = np.random.default_rng(5)
    rk = lambda z, k: int(np.linalg.matrix_rank(np.where(z <= k, rng.uniform(0.5, 1.5, z.shape), 0)))  # noqa: E731
    res["d even: pattern rank by number of vevs"] = {k: rk(b, k) for k in (4, 6, 8, 10, 12, 14, 16, 20, 30, 40, 98)}
    print("d even", b.tolist(), res["d even: pattern rank by number of vevs"], flush=True)
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    a = sys.argv[1:]
    {"orders": orders}[a[0]](*a[1:])
