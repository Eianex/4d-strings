# ruff: noqa: E501
"""Absolute normalisation and sign of nosusy_z3_masses: on the SU(3)^3 torus without the turn a scalar with charge a left SU(3) root is the gauge partner of a torus modulus.
Its mass from the two-point function against the second derivative of the vacuum energy (nosusy_torus.second): m^2 = -(3 / (2 pi^2)) I2.   Run: python FILE"""
import e6_z6i_masses as ms
import nosusy_torus as nt
import numpy as np
from nosusy_z3_masses import D16, FAC, func
from nosusy_z3_model import Model, lift

M = Model("A", np.zeros(25), D16)
M.sec = [(0, 0), (0, 1)]
q = np.zeros((2, 25))
q[:, 16:18] = 1, -1
R = np.zeros((2, 13))
R[0, 1] = R[1, 2] = 1                                                  # plane 1 with plane 1, plane 1 with plane 2
f = func(M, q, np.array([lift(x) for x in R]))
v = np.array([ms.zint(lambda z, t=complex(x, y): f(z, t), complex(x, y)) for x, y, _ in ms.nodes()])
print("two-point function", (ms.integrate(v, ms.nodes())[0] * FAC).round(3), "+-", (ms.spread(v, ms.nodes()) * abs(FAC)).round(3))
# the massless states make nt.second grow like tau_2, so the tail is f(top)/top^2, twice the one of nt.energy
top, t1, k = 3.8, np.arange(32) / 32 - .5, -3 / (2 * np.pi**2)
print("second derivative of the energy", [round(float(k * (nt.energy(s, 24, 24, top, Z=nt.second) + nt.second(t1 + 1j * top, s).real.mean() / (2 * top**2))), 3) for s in (True, False)])
