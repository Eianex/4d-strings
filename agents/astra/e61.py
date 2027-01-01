"""Run from the extracted ea6ee5a7 tree with its scripts on PYTHONPATH."""
import sys

import numpy as np
import build_exactmin as X
import build_exact73 as E

s, Q, _ = X.F.load("T61:0")


def evaluate(Y):
    X._right.clear()  # The upstream cache assumes an unchanged grid.
    loop = E.Loop(s)
    tau, wt = X.points(12, 14, 16, 18, Y)
    initial = E.L20.Zfun(loop, tau)
    change = X.sums(tau, np.arcsinh(1.), 0., 15.) - X.sums(tau, 0., 0., 15.)
    Z = initial + (X.coefs(s, Q, [88, 89, 90], tau) * change).sum((0, 1, 2))
    bulk = -(Z.real @ wt) / (32 * np.pi**4)
    last = -Z[-16:].real.mean() * Y
    # Compare freezing the last coefficient to using the massless count.
    values = [bulk + n / (64 * np.pi**4 * Y**2) for n in (last, 8)]
    print(Y, bulk, last, *values, flush=True)


if __name__ == "__main__":
    evaluate(float(sys.argv[1]))
