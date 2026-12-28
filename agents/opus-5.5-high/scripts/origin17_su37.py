"""origin-17: turns of the three right planes under each element of the SU(3)^7 model."""

import a2_11_second as sec
import numpy as np


def right_part():
    orb = sec.base("Z6I-swap")
    full = np.array((orb.ambient.inv() * orb.A * orb.ambient).tolist(), float)
    return np.round(full[22:, 22:]).astype(int)


if __name__ == "__main__":
    r = right_part()
    print(r)
    for k in range(1, 6):
        m = np.linalg.matrix_power(r, k)
        turned = [np.abs(m - np.eye(6))[2 * i : 2 * i + 2].any() for i in range(3)]
        turns = np.sort(np.round(np.angle(np.linalg.eigvals(m)) / 2 / np.pi, 4))
        print(k, "turns", turns.tolist(), "planes moved", [bool(x) for x in turned])
