# ruff: noqa: E501, E741
r"""a 17: quark observables of one vacuum  (task relations-13)

H_d (no parity separates it from the leptons) = the light doublet of the kind L or H_d with the largest down couplings.
"""
import numpy as np
from relations13_vacuum import physics


def observables(v, co=None):
    p = physics(v) if co is None else physics(v, co)
    L, s, _ = np.linalg.svd(p["Yu"])
    T = p["Yd of the four light doublets"]
    G = np.einsum("aij,bij->ab", T.conj(), T)
    w = np.linalg.eigh(G)[1][:, -1]
    Yd = np.tensordot(w.conj(), T, 1)
    Yd = np.tensordot(w, T, 1) if np.linalg.norm(Yd) < np.linalg.norm(np.tensordot(w, T, 1)) else Yd
    M, d, _ = np.linalg.svd(Yd)
    V = np.abs(L.conj().T @ M)                                          # rows t, c, u; columns b, s, d
    return {"y_t/g": s[0], "c/t": s[1] / s[0], "u/c": s[2] / s[1], "V_cb": V[1, 0], "V_us": V[2, 1], "V_ub": V[2, 0], "y_b/y_t": d[0] / s[0], "s/b": d[1] / d[0], "d/s": d[2] / d[1] if d[1] > 0 else 0,
            "cubic singular values": np.linalg.svd(p["cubic"])[1].tolist(), "plane part of H": p["plane part of H"], "plane part of the u": p["plane part of u"].tolist(),
            "lightest heavy u, d, H": [p[k][-2 if k[0] == "H" else -1] for k in ("u heavy", "d heavy", "H heavy")], "H heavy": p["H heavy"].tolist()}


def vector(o):
    return np.array([o["y_t/g"], np.log(o["c/t"]), o["V_cb"]])
