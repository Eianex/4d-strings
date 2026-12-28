# ruff: noqa: E501
"""One-loop vacuum energy of a string of nosusy_z3_model: V = -(M_s^4 / (2 (2 pi)^4)) int d^2tau/tau_2^3 Z, with the nodes of nosusy_torus.energy and the exact N_b - N_f in the tail.
Run: python FILE    (control: +0.2321 of nosusy_z3.py for the first string at the point SU(3)^3)"""
import numpy as np
from nosusy_torus import energy
from nosusy_z3_masses import D16, MODELS, etas, lam
from nosusy_z3_model import Model, fix


def vacuum(M, n, n1=10, n2=10, top=2.8):
    o, w = np.zeros((1, 25)), np.zeros((1, 1, 13))

    def Z(tau, _=None):
        t = np.asarray(tau, complex)
        return np.array([(lam(M, o, w, x) * etas(x) * x.imag).ravel()[0] for x in t.ravel()]).reshape(t.shape)
    return -energy(None, n1, n2, top, Z, n) / 2 / (2 * np.pi)**4


if __name__ == "__main__":
    for tor, name in ("A1", "E1", "E2", "E3"):
        M = Model(tor, MODELS[name], fix(MODELS[name], D16))
        n = M.massless()["n"]
        print(tor, name, "N_b - N_f", n, "V / M_s^4", round(float(vacuum(M, n)), 4), flush=True)
