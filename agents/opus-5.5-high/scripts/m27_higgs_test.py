# ruff: noqa: E501, E741
"""Focused checks of m27-higgs (about eight minutes).  Run: pytest m27_higgs_test.py"""
from functools import cache

import numpy as np
from m27_higgs_energy import PI, D, energy, frame, full, low, model, ray, structure
from m27_higgs_masses import Spect, frames


@cache
def E():
    return energy()


def test_flat_direction_and_up_coupling():
    o = structure()
    assert o["roots of the right algebra"] == 24 and o["[A, A*]"] < 1e-10 and abs(o["overlap of R(-K) and A*"] - 1) < 1e-9
    up = next(v for k, v in o.items() if k.startswith("up couplings"))
    assert len(up) == 3 and all(z[2] < 1e-6 for z in up)                     # one up quark, three colours, full right momentum conserved
    n = o["fermions by charge and |p.r1|"]
    assert n["colour 0.667"]["1.0"] == 6 and n["colour 0.333"]["1.0"] == 24 and n["- 1.000"]["1.0"] == 4      # 1 up, 4 down, 2 leptons


def test_pair_has_the_same_right_state():
    _, f = model()
    *_, i, j, _, _ = frame()
    k = [n for n in range(len(f["w"])) if np.abs(f["w"][n] + f["w"][i]).max() < 1e-5]
    assert any(np.abs(f["K"][n] - f["K"][i]).max() < 1e-6 for n in k) and abs(f["w"][i] @ f["w"][j]) < 1e-6


def test_curvature_gives_the_one_loop_mass():
    assert E().err[:2*D, :2*D].max() < 1e-3                                # whole numbers of states
    a, b = (E().dv(ray(x))/np.sinh(x)**2*48*PI**2 for x in (.01, .02))
    assert abs((4*a - b)/3 + 105.296) < .1


def test_charge_breaking_ray_is_lower_and_ends_in_a_tachyon():
    e = E()
    v = [e.dv(ray(.2, np.radians(f), PI/6)) for f in (0, 20, 45)]
    assert v[2] < v[1] < v[0] < 0
    assert low(e, ray(.26, PI/4, PI/6)) > 0 > low(e, ray(.27, PI/4, PI/6)) and low(e, ray(.43, 0, PI/6)) > 0 > low(e, ray(.44, 0, PI/6))


def test_two_frames_give_the_same_two_point_function():
    """Same scalar, torus of the string and torus of the deformation; the fields of odd power need the sectors a and a + 3."""
    M, f = model()
    cur, _, i, _, _, al = frame()
    al, w, r1 = np.array([full(x) for x in al]), f["w"], f["w"][i]
    n = next(n for n in range(len(w)) if f["a"][n] == 1 and abs(f["m2"][n] + 45.29) < .01 and abs(w[n] @ r1) < 1e-4)
    new, old = frames(f["K"][n]), [(k, abs(y)**2) for k, y in cur.raise_(full(f["K"][n]))]
    S, S0 = (Spect(M, r1, z, node=(2, 2, 2)) for z in (al, 0*al))
    A = np.einsum("tabc,at,ct->t", S.table(w[n], 1, [k for k, _ in new]) @ np.array([x for _, x in new]), S.th, S.ta.conj())
    B = np.einsum("tab,at->t", (S0.table(w[n], 1, [k for k, _ in old]) @ np.array([x for _, x in old]))[:, :, :, 0], S0.th) * S0.ta[0].conj()
    assert np.abs(A - B).max() < 1e-5*np.abs(B).max()
