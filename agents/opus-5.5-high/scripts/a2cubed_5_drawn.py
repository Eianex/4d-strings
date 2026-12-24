# ruff: noqa: E501
"""Forces of content 5 with the masses of random draws instead of one size for all vevs (a2cubed-5).

Vevs of the size the Fayet-Iliopoulos term fixes at random D = 0 points, coefficients of modulus 1/3 to 3; masses times
1.215e18 g_st GeV, at most M_s; V at the largest vev. Prints quantiles of the largest miss in 1/alpha and the share <= 0.5.
Run: python FILE FIELDS SET.json [DRAWS] [V Q: lightest copies whose mass is chosen]
"""

import json
import sys

import a2cubed_5_forces as fo
import a2cubed_5_lib as lib
import a2cubed_5_proton as pr
import numpy as np


def main(fields, path, draws=100, *free):
    d = lib.Data(fields)
    with open(path, encoding="utf8") as f:
        s = json.load(f)
    c = pr.Couple(d, [d.at[tuple(v)] for v in s["vevs"]], d.at[tuple(s["H_u"])], 6)
    rng = np.random.default_rng(0)
    copies = []
    for _ in range(int(draws)):
        r, m = c.draw(rng)
        x = [("V", r["largest vev"])]
        for n, k in (("Q", 3), ("d", 9), ("L", 5), ("e", 1)):
            x += [(n, v) for v in m[n + " masses"][:k]]
        for t in free:
            x.remove(max((c for c in x if c[0] == t), key=lambda c: -c[1]))
        copies.append(x)
    for su in (1e3, 1e4, 1e9, 1e10, 2e11, 2e12):
        miss = [min(fo.solve([(t, lambda ms, v=v: ms * min(1.0, fo.UNIT * v)) for t, v in x], list(free), su, x0)[0]
                    for x0 in np.arange(5.5, 25)) for x in copies]
        print(f"{su:.0e}", "miss 16, 50, 84 %:", np.round(np.quantile(miss, (0.16, 0.5, 0.84)), 2),
              "share <= 0.5:", np.mean(np.array(miss) <= 0.5), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
