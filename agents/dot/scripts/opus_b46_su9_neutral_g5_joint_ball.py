"""Contract interval left/right polynomials with interval Cauchy and Gram kernels."""

import argparse
import gzip
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from flint import acb, acb_mat, arb, ctx
from opus_b46_su9_neutral_g5_cauchy_ball_tube import radius
from opus_b46_su9_neutral_g5_right_pair_ball import deserialize


def _mat(x):
    return acb_mat(x.shape[0], x.shape[1], x.ravel().tolist())


def _arr(M):
    return np.array(M.entries(), dtype=object).reshape(M.nrows(), M.ncols())


def axis_transform(V, axis, matrix):
    X = np.moveaxis(V, axis, 0)
    Y = X.reshape(X.shape[0], -1)
    out = _arr(matrix * _mat(Y))
    return np.moveaxis(out.reshape(matrix.nrows(), *X.shape[1:]), 0, axis)


def dual_left(L, kernels, skip=None):
    val = L
    for axis, K in enumerate(kernels):
        if axis != skip:
            val = axis_transform(val, axis, K.transpose())
    return val


def summation(A, B):
    assert A.shape == B.shape
    n = A.size
    return (acb_mat(1, n, A.ravel().tolist()) * acb_mat(n, 1, B.ravel().tolist()))[0, 0]


def contract(L, R, kernels):
    return summation(dual_left(L, kernels), R)


def _mid(z):
    return acb(z.real.mid(), z.imag.mid())


def _abs(z):
    return acb(z.abs_upper())


def _error(z):
    return acb((z - _mid(z)).abs_upper())


def mul_error(L, R, K, C=None):
    """Midpoint with a first-order grouped error and all higher-order terms.

    K and C are real interval kernels. The two occurrences of each
    kernel share the same errors instead of being treated as independent.
    """
    t = perf_counter()
    L0 = np.vectorize(_mid)(L)
    R0 = np.vectorize(_mid)(R)
    matrices = (K, K) if C is None else (K, K, C, C)
    M0 = [np.vectorize(_mid)(M) for M in matrices]
    E = [np.vectorize(_error)(M) for M in matrices]
    kernels = list(map(_mat, M0))
    mid = contract(L0, R0, kernels)
    terms = {}
    for axis in range(len(kernels)):
        V = dual_left(L0, kernels, skip=axis)
        X = np.moveaxis(V, axis, 0).reshape(L.shape[axis], -1)
        Y = np.moveaxis(R0, axis, 0).reshape(R.shape[axis], -1)
        D = _arr(_mat(X) * _mat(Y).transpose())
        index = axis // 2
        terms[index] = terms.get(index, 0) + D
    err = arb(0)
    for index, D in terms.items():
        err += summation(np.vectorize(_abs)(D), E[index * 2]).real.upper()
    print("Center", mid, "first order error bound", err, "seconds", perf_counter() - t, flush=True)

    # All higher-order contributions, using positive midpoint and error
    # arrays. The input-block errors are included separately and can depend
    # on arbitrary kernels in the full interval (the triangle inequality).
    aL = np.vectorize(_abs)(L0)
    aR = np.vectorize(_abs)(R0)
    dL = np.vectorize(_error)(L)
    dR = np.vectorize(_error)(R)
    aK = [np.vectorize(_abs)(M) for M in M0]
    upper = [U + D for U, D in zip(aK, E, strict=True)]
    H = list(map(_mat, upper))
    err += contract(dL, aR + dR, H).real.upper() + contract(aL, dR, H).real.upper()
    # Positivity makes the subtraction rigorous, retaining every mixed term.
    h = contract(aL, aR, H)
    known = contract(aL, aR, list(map(_mat, aK)))
    for axis in range(len(E)):
        MS = [_mat(D if axis == j else U) for j, (U, D) in enumerate(zip(aK, E, strict=True))]
        known += contract(aL, aR, MS)
    rest = (h - known).real.nonnegative_part().upper()
    print(
        "Higher order bound", rest, "total", err + rest, "seconds", perf_counter() - t, flush=True
    )
    return mid + radius(err + rest)


def tensor(path, shape=None):
    if path.suffix == ".gz":
        with gzip.open(path, "rt") as f:
            d = json.load(f)
        return np.array(deserialize(d["coeffs"])[0], dtype=object).reshape(d["shape"])
    assert shape is not None
    d = json.loads(path.read_text())
    return np.array(deserialize(d)[0], dtype=object).reshape(shape)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--left", type=Path, required=True)
    parser.add_argument("--right", type=Path, required=True)
    parser.add_argument("--kernel", type=Path, required=True)
    parser.add_argument("--save", type=Path)
    parser.add_argument("--derivative", action="store_true")
    args = parser.parse_args()
    ctx.prec = 200
    left = tensor(args.left, (6, 10, 6, 10))
    right = tensor(args.right, (5, 9, 5, 9))
    data = json.loads(args.kernel.read_text())
    K = np.array(deserialize(data["K"])[0], dtype=object).reshape(60, 45)
    C = np.array(deserialize(data["C"]), dtype=object)
    full = left.ndim == 6
    assert right.ndim == left.ndim
    if full:
        left = left.reshape(60, 60, 9, 9)
        right = right.reshape(45, 45, 9, 9)
    else:
        left = left.reshape(60, 60)
        right = right.reshape(45, 45)
    for v in (left, right):
        # Both crosses use the same kernel and the right numerator is
        # symmetric; only the simultaneous-exchange-even part contributes.
        v[:] = (v + v.swapaxes(0, 1)) / 2
    right = np.vectorize(lambda z: z.conjugate())(right)
    kernels = [_mat(K), _mat(K)]
    if full:
        kernels += [_mat(C), _mat(C)]
    t = perf_counter()
    v = contract(left, right, kernels)
    print("Direct joint enclosure", v, "seconds", perf_counter() - t, flush=True)
    if args.derivative:
        w = mul_error(left, right, K, C if full else None)
        assert v.overlaps(w)
        print("Grouped first-order enclosure", w, flush=True)
        if max(w.real.rad(), w.imag.rad()) < max(v.real.rad(), v.imag.rad()):
            v = w
    if args.save:
        from opus_b46_su9_neutral_g5_right_pair_ball import serialize

        args.save.write_text(json.dumps(serialize([[v]])) + "\n")


if __name__ == "__main__":
    main()
