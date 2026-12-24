"""An even self-dual (22, 6) lattice where a true Z6-I twist and phi = (1/3, -1/3, 0) commute (task
z3xz6).

Left E6 + E6 + A2 + E8, right A2^3, glue (1, -1, 0; 1, 0, 0), (0, 0, 1; 0, 1, 0), (1, 1, 0; 0, 0,
1).
theta: exchange of the two E6 and -1 on the left A2 (eight signs -1), right (1/6, 1/6, -1/3);
phi: only on the right. Existence only: no model on this lattice is counted here.
Run: PYTHONPATH=src python FILE
"""

import json
from pathlib import Path

import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import niemeier_e6 as ne
from strings4d.leech import _int_row_reduce

A2 = sp.Matrix([[2, -1], [-1, 2]])
R = sp.Matrix([[0, 1], [-1, -1]])  # 120 degrees


def main():
    c, om = ne.E6_CARTAN, list(ne.OMEGA1)
    w = list(A2.inv().row(0))
    e8 = fa.e8_basis()
    form = sp.diag(c, c, A2, sp.eye(8), -A2, -A2, -A2)
    z6, z2, z8 = [0] * 6, [0] * 2, [0] * 8
    neg = [-x for x in om]
    glue = [
        om + neg + z2 + z8 + w + z2 + z2,
        z6 + z6 + w + z8 + z2 + w + z2,
        om + om + z2 + z8 + z2 + z2 + w,
    ]
    rows = [
        list(x) for x in sp.diag(sp.eye(6), sp.eye(6), sp.eye(2), e8, sp.eye(6)).tolist()
    ] + glue
    h, _, r = _int_row_reduce(np.array([[int(6 * x) for x in y] for y in rows], dtype=object))
    b = sp.Matrix(h[:r]) / 6
    g = b * form * b.T
    assert r == 28 and abs(g.det()) == 1 and all(x.is_integer for x in g)
    assert all(g[i, i] % 2 == 0 for i in range(28))
    swap = sp.zeros(12, 12)
    swap[:6, 6:], swap[6:, :6] = sp.eye(6), sp.eye(6)
    # third plane: 60 -> 120 degrees; it must act trivially on A2*/A2, the first two as -1
    theta = sp.diag(swap, -sp.eye(2), sp.eye(8), -(R * R), -(R * R), R * R)
    phi = sp.diag(sp.eye(22), R, R * R, sp.eye(2))
    act = {}
    for name, m in (("theta", theta), ("phi", phi)):
        assert m * form * m.T == form
        a = b * m * b.inv()
        assert all(x.is_integer for x in a), name
        act[name] = a
    a, f = act["theta"], act["phi"]
    one = sp.eye(28)
    assert a * f == f * a and a**6 == one and f**3 == one and a**3 != one and a**2 != one
    g3 = a**3 * g
    assert all(g3[i, i] % 2 == 0 for i in range(28))  # no doubling of the order

    def deg(m):
        k = m - one
        _, u, rk = _int_row_reduce(k.tolist())
        inv = sp.Matrix(u[rk:]) if rk < 28 else None
        det = 1 if inv is None else abs((inv * g * inv.T).det())
        ev = np.linalg.eigvals(np.array(m.tolist(), float))
        full = np.prod([abs(1 - x) for x in ev if abs(1 - x) > 1e-6])
        return 28 - rk, int(det), round(float(np.sqrt(full / float(det))), 6)

    out = {
        n: dict(zip(("rank fixed", "det fixed", "fixed points"), deg(m), strict=True))
        for n, m in {
            "theta": a,
            "theta^2": a**2,
            "theta^3": a**3,
            "phi": f,
            "theta phi": a * f,
            "theta phi^2": a * f * f,
            "theta^2 phi": a * a * f,
            "theta^3 phi": a**3 * f,
        }.items()
    }
    print(json.dumps(out, indent=1))
    p = Path(__file__).parents[1] / "data/z3xz6.json"
    d = json.loads(p.read_text())
    d["lattice with right A2^3"] = out
    p.write_text(json.dumps(d, indent=1) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
