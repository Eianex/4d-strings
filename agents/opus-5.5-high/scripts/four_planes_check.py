"""Directed checks of the task four-planes (about one minute). Run: python four_planes_check.py"""

import four_planes_best as fb
import four_planes_cycle as cy
import numpy as np

ZERO2 = np.zeros(2)


def main():
    first = (np.array([1, 0, 0, 0, 0, 0]) / 3, ZERO2, ZERO2), (np.zeros(6), ZERO2, ZERO2)
    one, worst = cy.links(first)
    assert worst < 1e-6 and max(abs(abs(k) - 1) for _, k in one.values()) < 1e-6
    # the constants of the rotations do not depend on the shifts
    assert cy.table(first) == cy.table(fb.MODEL)
    assert cy.phases(fb.MODEL, cy.table(first))[2] < 1e-9
    # control: shifts that break the level matching of phi omega are not modular invariant
    wrong = fb.MODEL[0], (fb.MODEL[1][0], ZERO2, np.array([1.0, 0]) / 3 * 2.5)
    assert cy.phases(wrong, cy.table(first))[2] > 0.1

    alg, fs, cubics, singlet = fb.build()
    assert alg.names == ["SO(10)_3", "SU(3)_1"] and alg.neutral == 10
    number = {}
    for x in fs:
        lab = x[2][0]
        kind = {45: "45", 10: "10", 1: "1"}.get(x[3][0]) or ("16bar" if lab[2] else "16")
        number[kind] = number.get(kind, 0) + x[5]
    assert number == {"45": 3, "16bar": 7, "16": 4, "10": 11, "1": 23}, number
    assert max(fb.anomalies(fs).values()) < 0.01  # charges are rounded to four decimals
    v, s, c, a = (
        (x, (0, 0)) for x in ((0, 0, 0, 0, 1), (0, 0, 1, 0, 0), (0, 0, 0, 1, 0), (0, 1, 0, 0, 0))
    )
    assert singlet(s, s, v) and singlet(s, c, a) and singlet(v, v, a)
    assert not singlet(s, c, v) and not singlet(s, s, a) and not singlet(s, s, s)

    s1 = next(i for i, x in enumerate(fs) if x[3][0] == 45 and x[0] == (1, 2))
    s2 = next(i for i, x in enumerate(fs) if x[3][0] == 45 and x[0] == (2, 1))
    neutral = [i for i, x in enumerate(fs) if x[3][0] == 1 and np.abs(np.array(x[4])).max() < 1e-3]
    higgs = [i for i, x in enumerate(fs) if x[3][0] == 10 and x[0] == (0, 2)][1]
    for seed in range(5):
        vev = dict.fromkeys(neutral, (0, 0, 1)) | {s1: (0, 0, 0), s2: (0, 0, 0)}
        _, sv = fb.masses(fs, cubics, higgs, vev, seed)
        assert all(abs(m[0] - m[1]) < 1e-9 < m[1] and m[2] < 1e-9 for m in sv.values())
        vev = dict.fromkeys(neutral, (0, 0, 0)) | {s1: (1, 0, 0), s2: (0.6, 1, 0)}
        light, sv = fb.masses(fs, cubics, higgs, vev, seed)
        assert all(m[0] > 1e-3 and m[1] < 1e-9 for m in sv.values())
        assert set(light.values()) == {5}
    print("all checks pass")


if __name__ == "__main__":
    main()
