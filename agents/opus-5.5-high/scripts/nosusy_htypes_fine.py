# ruff: noqa: E501, E741
r"""Independent check of nosusy_htypes_mass: one-loop masses integrated with a finer rule (56 values of tau) than nosusy_e6_masses (31)  (task nosusy-htypes).
Run: python FILE V fields COEF.json     (V and fields: numbers with commas; prints integrated and counted smooth parts)"""
import sys
import time

import e6_vacuum_energy as ve
import e6_z6i_masses as ms
import nosusy_z3_masses as nm
import numpy as np
from nosusy_e6_engine import Left
from nosusy_e6_masses import M6, fields
from nosusy_fall_strings import lines
from nosusy_htypes_classes import Vectors
from nosusy_htypes_flat import Mass
from nosusy_htypes_mass import table
from nosusy_z3_model import lift
from scipy.special import expn

TOP = 4.


def nodes(ny=8, nx=6, nl=4):
    out = []
    for x, wx in zip(*ve.gauss(nx, 0., .5), strict=True):
        for y, wy in zip(*ve.gauss(nl, np.sqrt(1 - x * x), 1.), strict=True):
            out.append((x, y, 2 * wx * wy / y**2))
    for u, wu in zip(*ve.gauss(ny, 1 / TOP, 1.), strict=True):
        out += [(x, 1 / u, wu / 4) for x in (1 / 16, 3 / 16, 5 / 16, 7 / 16)]
    return out, nx * nl


def integrated(L, V, keep):
    M, (nd, low) = M6(L, V), nodes()
    fl = [fields(M)[0][i] for i in keep]
    f = nm.func(M, np.array([x[1] for x in fl]), np.array([lift(x[2]) for x in fl]))
    v = np.array([ms.zint(lambda z, tau=complex(x, y): f(z, tau), complex(x, y)) for x, y, _ in nd]).real
    body = np.array([n[2] for n in nd]) @ v
    ys, g = np.array([n[1] for n in nd[low:]]).reshape(-1, 4)[:, 0], v[low:].reshape(-1, 4, len(keep)).mean(1)
    o, k, out = np.argsort(ys), 2 * np.pi / 3, []
    ys, g = ys[o], g[o]
    for m in (2, 3):
        C = np.linalg.solve(np.exp(-k * np.outer(ys[-m:], np.arange(m))), g[-m:])
        out.append((body + sum(C[i] * expn(2, k * i * TOP) / TOP for i in range(m))) * nm.FAC)
    return fl, out


if __name__ == "__main__":
    L, V, keep, t0 = Left("E6E6E6A2A2"), tuple(int(x) for x in sys.argv[1].split(",")), [int(x) for x in sys.argv[2].split(",")], time.time()
    mass, T, ln = Mass(sys.argv[3]), table(Vectors(L, V)), lines()
    fl, (a, b) = integrated(L, V, keep)
    for i, x, u, w in zip(keep, fl, a, b, strict=True):
        c = ln[tuple(np.round(x[2], 4))][1]
        print(V, "field", i, "class", c, "dim", x[4], "integrated", round(float(w), 3), "+-", round(float(abs(u - w)), 3), "counted", round(float(mass(T, c, x[1][None])[0][0]), 3), round(time.time() - t0), "s", flush=True)
