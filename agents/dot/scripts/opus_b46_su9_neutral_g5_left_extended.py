"""Numerical extended-precision linear algebra for the left W18 numerator.

This is not interval arithmetic. The binary64 SVD only chooses an invertible
column minor; its singular vectors do not enter the computed result.
"""

import numpy as np


def eliminate(matrix, rhs=None):
    """Batched partial-pivoting determinant and optional solve in input precision."""
    x = matrix.copy()
    n = x.shape[-1]
    batch = x.shape[:-2]
    assert x.shape[-2] == n
    x = x.reshape(-1, n, n)
    slots = np.arange(len(x))
    det = np.ones(len(x), dtype=x.dtype)
    y = None if rhs is None else rhs.copy().reshape(-1, n, rhs.shape[-1])
    for i in range(n):
        row = i + np.argmax(abs(x[:, i:, i]), axis=1)
        tmp = x[:, i].copy()
        x[:, i] = x[slots, row]
        x[slots, row] = tmp
        if y is not None:
            tmp = y[:, i].copy()
            y[:, i] = y[slots, row]
            y[slots, row] = tmp
        pivot = x[:, i, i]
        det *= np.where(row == i, pivot, -pivot)
        scale = np.where(pivot != 0, pivot, 1)
        q = x[:, i + 1 :, i] / scale[:, None]
        x[:, i + 1 :, i + 1 :] -= q[:, :, None] * x[:, i, None, i + 1 :]
        if y is not None:
            y[:, i + 1 :] -= q[:, :, None] * y[:, i, None]
    if y is None:
        return det.reshape(batch)
    for i in range(n - 1, -1, -1):
        pivot = x[:, i, i]
        scale = np.where(pivot != 0, pivot, 1)
        y[:, i] = (y[:, i] - np.sum(x[:, i, i + 1 :, None] * y[:, i + 1 :], axis=1)) / scale[
            :, None
        ]
    y[det == 0] = 0
    return det.reshape(batch), y.reshape(rhs.shape)


def complementary_minors(mat, ids, i, j):
    """Form the kernel frame with columns i,j as free coordinates."""
    pivot = np.take_along_axis(mat, ids[..., None, :], axis=-1)
    free = np.stack((i, j), axis=-1)
    rhs = np.take_along_axis(mat, free[..., None, :], axis=-1)
    determinant, solution = eliminate(pivot, -rhs)
    v = np.zeros((*mat.shape[:-2], mat.shape[-1], 2), dtype=mat.dtype)
    np.put_along_axis(v, ids[..., None], solution, axis=-2)
    np.put_along_axis(v, i[..., None, None], np.array((1, 0)), axis=-2)
    np.put_along_axis(v, j[..., None, None], np.array((0, 1)), axis=-2)
    a, b = v[..., :, 0], v[..., :, 1]
    wedge = a[..., :, None] * b[..., None, :] - b[..., :, None] * a[..., None, :]
    return wedge * (determinant * (-1) ** (1 + i + j))[..., None, None]


def grid(radius, n, offset=0, *, extended=False):
    dtype = np.longdouble if extended else np.float64
    pi = np.arccos(-dtype(1))
    return dtype(radius) * np.exp(2j * pi * (np.arange(n, dtype=dtype) + dtype(offset)) / n)


def transformed(values, offsets):
    """DFT preserving both the input precision and the roots-of-unity offsets."""
    nums = (
        np.arange(n, dtype=values.real.dtype) + o
        for n, o in zip(values.shape, offsets, strict=True)
    )
    pi = np.arccos(-values.real.dtype.type(1))
    factors = [
        np.exp(-2j * pi * np.outer(np.arange(n), q) / n) / n
        for n, q in zip(values.shape, nums, strict=True)
    ]
    return np.einsum("abcdef,ia,jb,kc,ld,me,nf->ijklmn", values, *factors, optimize=True)


def sample_dual(weights, radii, offsets=(0,) * 6):
    """Transpose the interpolation map: weights acting directly on samples.

    The return value is bilinear (no complex conjugation). Uniform absolute
    errors per sample amplify by the 1-norm of these sample weights.
    This routine gives floating-point diagnostics, not interval bounds.
    """
    assert len(weights.shape) == len(radii) == len(offsets) == 6
    dtype = weights.real.dtype.type
    pi = np.arccos(-dtype(1))
    transforms = []
    for n, r, o in zip(weights.shape, radii, offsets, strict=True):
        k = np.arange(n, dtype=weights.real.dtype)
        phase = np.exp(-2j * pi * np.outer(k + dtype(o), k) / n)
        transforms.append(phase / (n * dtype(r) ** k))
    return np.einsum("abcdef,ia,jb,kc,ld,me,nf->ijklmn", weights, *transforms, optimize=True)
