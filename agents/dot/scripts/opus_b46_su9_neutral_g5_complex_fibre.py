"""Non-real reflection-fixed W18 branch fibre: a numerical sign check."""

import argparse
import gzip
import json
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from flint import ctx
from opus_b46_su9_neutral_g5_cauchy_table import contract_six, recurrence, table
from opus_b46_su9_neutral_g5_fibre_fixture import branches, ordered_coordinates
from opus_b46_su9_neutral_g5_left_axial import full
from opus_b46_su9_neutral_g5_right_pair_ball import serialize
from opus_b46_su9_neutral_g5_right_profiles import evaluate, load, save, spectator_grid
from opus_b46_su9_neutral_g5_right_spectator_ball import interpolate

RADII = tuple(map(F, (".30", ".42")))


def mids(data):
    return np.vectorize(lambda x: complex(float(x.real.mid()), float(x.imag.mid())))(data)


def right(engine, samples, path, workers, interleaved=False):
    b = branches(interleaved)
    if not samples.exists():
        v = evaluate(engine, spectator_grid(*RADII), masked=True, workers=workers, branches=b)
        save(samples, v)
    r = interpolate(load(samples), RADII, b)
    np.save(path, mids(r))
    with gzip.open(path.with_name("right-ball.json.gz"), "wt") as f:
        json.dump(
            {"shape": r.shape, "coeffs": serialize([r.ravel().tolist()])}, f, separators=(",", ":")
        )


def left(path, workers, interleaved=False):
    rad = tuple(np.longdouble(x) for x in (".27", ".34", ".30", ".39", ".43", ".43"))
    b = np.array(
        [
            np.longdouble(x) / 200 + np.clongdouble(1j) * y / 100
            for x, y in ordered_coordinates(interleaved)
        ]
    )
    z = full(rad, workers, extended=True, branches=b)
    np.save(path, z.transpose(1, 0, 3, 2, 4, 5))


def kernels(path):
    b = np.array(mids(branches()))
    for n, p, c, angle in ((20, 7, 80, 0), (26, 9, 112, 0), (36, 11, 144, 0.13)):
        K, A, C, err = table(b, n, p, c, angle=angle)
        print("Kernel grid", n, p, c, "Cauchy recurrence", recurrence(K, A, C), err, flush=True)
        assert np.allclose(C, C.conj().T)
        np.savez(path.with_name(path.name + str(n) + ".npz"), kernel=K, gram=C)


def combine(directory, interleaved=False, kernel_directory=None):
    L = np.load(directory / "left.npy")
    R = np.load(directory / "right.npy").transpose(1, 0, 3, 2, 4, 5)
    b = np.array(mids(branches(interleaved)))
    # On the fixed locus W*g has the sign of the two remaining real differences.
    orient = np.sign((b[0] - b[11]).real * (b[1] - b[10]).real)
    g = (b[0] - b[1]) ** 10 / np.prod(((b[2:10] - b[0]) * (b[2:10] - b[1])) ** 3)
    def rephase(T, factor):
        q = factor * T * 1j ** (np.indices(T.shape).sum(axis=0) % 4)
        rel = np.linalg.norm(q.imag) / np.linalg.norm(q)
        print("Tensor phase residual", float(rel), flush=True)
        assert rel < 1e-8

    rephase((L + L.transpose(2, 3, 0, 1, 4, 5)) / 2, 1 / g)
    rephase(R, np.exp(1j * np.pi / 6))
    for n in (20, 26, 36):
        f = np.load((kernel_directory or directory) / ("k" + str(n) + ".npz"))
        val = contract_six(L, R, f["kernel"], f["gram"])
        v = np.exp(-1j * np.pi / 6) * val / g
        print(
            "Physical fibre", n, val, "phase-removed I/g", v, "signed", orient * v.real, flush=True
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part", choices=("right", "left", "kernels", "combine"))
    parser.add_argument("directory", type=Path)
    parser.add_argument("--engine", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--interleaved", action="store_true")
    parser.add_argument("--kernel-directory", type=Path)
    args = parser.parse_args()
    ctx.prec = 200
    d = args.directory
    d.mkdir(exist_ok=True, parents=True)
    if args.part == "right":
        right(args.engine, d / "right.json.gz", d / "right.npy", args.workers, args.interleaved)
    elif args.part == "left":
        left(d / "left.npy", args.workers, args.interleaved)
    elif args.part == "kernels":
        kernels(d / "k")
    else:
        combine(d, args.interleaved, args.kernel_directory)


if __name__ == "__main__":
    main()
