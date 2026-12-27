# ruff: noqa: E501
"""Exact discrete R symmetries of content 28 (task a2cubed-28-rsym): complete list at order 3.

The symmetry group on operators is U(1)^11 x Z3 and W is charged only under the Z3. An exact R symmetry left by a vacuum
of charge rank 11 has finite order 3^a m, its m-th power is an R symmetry of order 3^a, and for a > 1 the vacuum also
leaves an ordinary character of order 3. So a condition that fails for all characters of order 3, W charged or not, fails
for every exact R symmetry. Conditions, one after another: masses of the d and e pairs, one Higgs pair at most, D-flat
with rank 11, up, down and lepton matrices. The sextet and the weak triplet may stay massless.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import itertools
import json
import time
from collections import Counter

import a2cubed_28_challenge_rules as ru
import a2cubed_28_challenge_symmetries as sy
import numpy as np


def ranks(ph, chi, par, y):
    """[(ranks, H_u is the one of the top, mu forbidden, light sextet, light W3, QQQL, uude, udd, QLd, LLe, LH)]."""
    if par is None:
        c, mods = [chi], (3,)
    else:
        c, mods = [chi, par], (3, 2)
    c = np.array(c)
    x = [tuple(int(v) for v in r) for r in (ph.y @ c.T) % np.array(mods)]
    w = tuple(int(v) for v in (ph.w @ c.T) % np.array(mods))
    g = {a: [x[i] for i in t] for a, t in ph.legs.items()}
    db, d = sy.left(g["D"], g["d"], w, mods)
    eb, e = sy.left(g["E"], g["e"], w, mods)
    h, lep = sy.left(g["H"], g["L"], w, mods)
    if db or eb or len(h) > 1:
        return []
    neg = lambda *t: tuple((z - sum(v)) % k for z, k, *v in zip(w, mods, *t, strict=True))  # noqa: E731
    six, w3 = (bool(((v @ c.T - np.array(w)) % np.array(mods)).any()) for v in ph.self_mass)
    out = []
    on = lambda *t: not any(neg(*t))  # noqa: E731
    for hu in (h or sorted(set(g["H"]))):
        for hd in (sorted(set(lep)) if h else [neg(hu)]):
            ls = list(lep)
            if h:
                ls.remove(hd)
            q, u = g["Q"], g["u"]
            out.append({"ranks": (sy.match(q, u, hu, w, mods), sy.match(q, d, hd, w, mods), sy.match(ls, e, hd, w, mods)),
                        "top cubic": hu == x[ph.top], "mu forbidden": bool(h), "six light": six, "W3 light": w3,
                        "QQQL": any(on(q[i], q[j], q[k], b) for i, j, k in itertools.combinations_with_replacement(range(3), 3) if not i == j == k for b in ls),
                        "uude": any(on(u[i], u[j], a, b) for i, j in itertools.combinations(range(3), 2) for a in d for b in e),
                        "dim 4": any(on(a, d[i], d[j]) for a in u for i, j in itertools.combinations(range(3), 2))
                        and any(on(a, b, z) for a in q for b in ls for z in d)})
    return out


def main():
    t0 = time.time()
    sp, gr, ph, t, par = sy.main()
    s, res = np.array(t.s), {}
    for tag, within, p in (("67 even", par[1], par[0]), ("99", np.arange(99), None)):
        ins, c, best = np.isin(np.arange(99), within), Counter(), []
        for chi in ph.characters(3):
            x, w = chi @ ph.y.T % 3, chi @ ph.w % 3
            ev = (x[:, s] == 0) & ins
            ok = np.ones(len(chi), bool)
            for a, b in (("D", "d"), ("E", "e"), ("H", "L")):
                ca = np.stack([(x[:, ph.legs[a]] == v).sum(1) for v in range(3)], 1)
                cb = np.stack([(x[:, ph.legs[b]] == v).sum(1) for v in range(3)], 1)
                cb = np.take_along_axis(cb, (w[:, None] - np.arange(3)) % 3, 1)
                ok &= len(ph.legs[a]) - np.minimum(ca, cb).sum(1) <= (a == "H")
            for i in range(len(chi)):
                if (chi[i] % 3).any():
                    c["R" if w[i] else "ordinary", "all"] += 1
            for i in np.flatnonzero(ok):
                kind = "R" if w[i] else "ordinary"
                if not (chi[i] % 3).any():
                    continue
                c[kind, "count of masses"] += 1
                o = ranks(ph, chi[i], p, None)
                if not o:
                    continue
                c[kind, "d, e, L masses"] += 1
                on = np.flatnonzero(ev[i])
                if len(on) < 11 or np.linalg.matrix_rank(t.a[:, on], 1e-8) < 11:
                    continue
                c[kind, "rank 11"] += 1
                r = t.flat(on)
                if not r or r[1] < 11:
                    continue
                c[kind, "D-flat"] += 1
                for z in o:
                    if min(z["ranks"]) == 3 and not z["dim 4"]:
                        c[kind, "D-flat", "SAFE: some Higgs choice with ranks (3, 3, 3) and no dimension-4 proton decay"] += 1
                z = max(o, key=lambda z: (min(z["ranks"]), sum(z["ranks"]), z["mu forbidden"], z["top cubic"]))
                c[kind, "D-flat", str(z["ranks"]), "mu forbidden" if z["mu forbidden"] else "mu", "top cubic" if z["top cubic"] else "-"] += 1
                best.append({"chi": chi[i].tolist(), "kind": kind, "on": len(on), "positions": on.tolist(), **z})
        print(tag, round(time.time() - t0), "s")
        for k, v in sorted(c.items(), key=str):
            print("   ", k, v, flush=True)
        best.sort(key=lambda z: (z["kind"] != "R", -min(z["ranks"]), -sum(z["ranks"])))
        good = [z for z in best if z["kind"] == "R" and min(z["ranks"]) >= 2 and sum(z["ranks"]) >= 8 and z["top cubic"]]
        print("   R, ranks >= (3, 3, 2) in some order, cubic top (best Higgs choice): (ranks, mu forbidden, dimension-4 proton decay, QQQL, six light, W3 light)")
        for k, v in sorted(Counter((z["ranks"], z["mu forbidden"], z["dim 4"], z["QQQL"], z["six light"], z["W3 light"]) for z in good).items()):
            print("      ", k, v)
        res[tag] = {"counts": {" | ".join(k): v for k, v in c.items()}, "best": [z for z in good if z["mu forbidden"] or not z["dim 4"] or not z["QQQL"]]}
    ru.DATA.joinpath("a2cubed_28_rsym_discrete.json").write_text(json.dumps(res, separators=(",", ":"), default=int) + "\n")


if __name__ == "__main__":
    main()
