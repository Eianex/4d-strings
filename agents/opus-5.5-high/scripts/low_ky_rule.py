# ruff: noqa: E501, E741
"""The k_Y that needs no help from extra pairs, for each superpartner mass m_S  (task low-ky, step 1)

One loop, no string thresholds, string scale 5.27e17 g GeV (m32_forces.py).  Rule of forces-filter: sum p l = D(x) = A2 + 2/3 A3 - A1 + (k_Y - 5/3) x, x = 1/alpha at the string scale.
Extra d pairs and Higgs pairs have p = 0: they only lower A3 and A2 to x.  So D = 0 is the value of k_Y with no lucky masses:  k*(x) = 5/3 - (A2 + 2/3 A3 - A1) / x,  x at most min(A2, A3).
'none': no pair at all; then A2 and A3 themselves must agree, 'gap' = A2 - A3 at the string scale, k = A1 / x with x their mean.
'error': change of k* when each of the three 1/alpha moves by 0.5 (thresholds, two loops), worst sign.
Run: python low_ky_rule.py OUT.json
"""
import json
import sys

import numpy as np
from m32_forces import bare
from scipy.optimize import brentq

MS = (3e3, 1e5, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12)


def kstar(x, ms):
    a = bare(x, ms)
    return 5 / 3 - (a[1] + 2 / 3 * a[2] - a[0]) / x


if __name__ == "__main__":
    out = []
    for ms in MS:
        x0 = brentq(lambda x: bare(x, ms)[1:].mean() - x, .5, 60)                              # noqa: B023
        a = bare(x0, ms)
        xm = brentq(lambda x: min(bare(x, ms)[1:]) - x, .5, 60)                                # noqa: B023
        r = {"m_S": ms, "none": {"x": round(x0, 2), "gap A2 - A3": round(a[1] - a[2], 2), "k_Y": round(a[0] / x0, 3)}, "d and H pairs": {"largest x": round(xm, 2)}}
        for x in (xm, 20., 15., 10.):
            if x <= xm:
                l = bare(x, ms)[1:] - x
                r["d and H pairs"][f"x = {x:.3g}"] = {"k_Y": round(kstar(x, ms), 3), "error": round((8 / 3 * .5) / x, 3), "help wanted H, d": [round(float(z), 1) for z in l], "largest help": round(float(np.log(5.27e17 * np.sqrt(4 * np.pi / x) / ms) / 2 / np.pi), 2)}
        out.append(r)
        print(json.dumps(r))
    json.dump(out, open(sys.argv[1], "w"), indent=0)
