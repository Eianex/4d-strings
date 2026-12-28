# ruff: noqa: E501
"""The lemma of origin18_lemma.py in D = 4: a scalar J psi_i of the untwisted sector gets its smooth one-loop mass only from the string before the turn (sectors of h), divided by 3.
Pointwise in tau, strings 1005 and 1114 (nosusy-z3), which have no anomalous U(1).   Run: python FILE   (a minute)"""
import json
from pathlib import Path

import e6_z6i_masses as ms
import numpy as np
from nosusy_z3_masses import FAC, fields, func, lift
from nosusy_z3_model import Model

DATA = json.loads((Path(__file__).parents[1] / "data/nosusy_z3_models.json").read_text())

if __name__ == "__main__":
    for i in (1005, 1114):
        m = next(x for x in DATA if x["i"] == i)
        M = Model("E", m["v"], m["delta"])
        fl, _ = fields(M)
        fl = [x for x in fl if x[0][0] == 0]
        q, w = np.array([x[1] for x in fl]), np.array([lift(x[2]) for x in fl])
        for tau in (.165 + .99j, .335 + 1.03j, .25 + 1.45j):
            g = []
            for sec in (M.sec, [(0, 0), (0, 1)]):
                M.sec, keep = sec, M.sec
                f = func(M, q, w)
                g.append(ms.zint(lambda z, t=tau, f=f: f(z, t), tau).real / (1 if len(sec) == 6 else 3))
                M.sec = keep
            print(i, tau, "tau2 int F: whole string", g[0].round(2), "h sectors / 3", g[1].round(2), "in mass units", (np.array(g) * FAC).round(3).tolist(), flush=True)
