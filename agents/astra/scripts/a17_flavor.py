"""Recompute flavor in A17 from neutral vevs and two Higgs directions.

Frozen tensors exported by a17_export.py from the R9743 data. Do not use
the fitted rotations or assign a mass to a state by column position.
"""

import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
UP = ("uU", "u2", "u0")
DOWN = ("da", "db", "d1")
PLUS = ("P", "Ha", "Hb", "H2")
MINUS = ("L0", "L2")


def fields(data, names, v):
    cuts = np.cumsum([0] + [data["shape"][k] for k in names])
    assert len(v) == cuts[-1]
    return {k: v[cuts[i] : cuts[i + 1]] for i, k in enumerate(names)}


def evaluate(point):
    data = json.loads((ROOT / "a17_input.json").read_text())
    v, hu, hd = (np.array(point[k][0]) + 1j * np.array(point[k][1]) for k in ("v", "hu", "hd"))
    neutral = fields(data, data["neutral"], v)

    def contract(term, values):
        shape, sparse = data["tensors"][term]
        entries = np.array(sparse)
        coeff = entries[:, -1].astype(complex)
        indices = []
        dims = []
        for j, k in enumerate(term.split()):
            if k in values:
                coeff *= values[k][entries[:, j]]
            else:
                indices.append(entries[:, j])
                dims.append(shape[j])
        out = np.zeros(dims, complex)
        np.add.at(out, tuple(indices), coeff)
        return out

    f = {k: np.zeros_like(w) for k, w in neutral.items()}
    for term in data["W"]:
        for k in term.split():
            f[k] += contract(term, {t: w for t, w in neutral.items() if t != k})
    gen, i, j, g, b = np.array(data["generators"]).T
    d = np.zeros(int(max(gen)) + 1, complex)
    np.add.at(d, gen.astype(int), (g + 1j * b) * v[i.astype(int)].conj() * v[j.astype(int)])

    def matrix(rows, cols, values):
        def entry(a, b):
            out = np.zeros((data["shape"][a], data["shape"][b]), complex)
            for term in data["mass"]:
                names = [k for k in term.split() if k not in values]
                if names == [a, b]:
                    out += contract(term, values)
                if names == [b, a]:
                    out += contract(term, values).T
            return out

        return np.block([[entry(a, b) for b in cols] for a in rows])

    def light(m, n):
        _, s, vh = np.linalg.svd(m)
        assert np.count_nonzero(s > 1e-9) == m.shape[1] - n
        return vh[-n:].conj().T, s[m.shape[1] - n - 1]

    u, gu = light(matrix(["ubar"], UP, neutral), 3)
    down, gd = light(matrix(["dbar"], DOWN, neutral), 3)
    mh = matrix(MINUS, PLUS, neutral)
    _, gh = light(mh, 1)
    left, _ = light(mh.T, 4)

    def yukawa(names, h, cols, kernel):
        return matrix(["Q"], cols, neutral | fields(data, names, h)) @ kernel

    yu = yukawa(PLUS, hu, UP, u)
    yd = yukawa(MINUS, hd, DOWN, down)
    all_down = np.array([yukawa(MINUS, h, DOWN, down).ravel() for h in left.T])
    basis = left.conj().T @ hd
    gram = all_down.conj() @ all_down.T
    leak = np.linalg.norm(all_down - np.outer(basis.conj(), yd.ravel()))
    a, us, _ = np.linalg.svd(yu)
    b, ds, _ = np.linalg.svd(yd)
    ckm = a.conj().T @ b
    quartet = ckm[2, 1] * ckm[1, 0] * (ckm[2, 0] * ckm[1, 1]).conj()
    return dict(
        residual=max(
            *(np.max(abs(t)) for t in f.values()),
            max(abs(d)),
            np.linalg.norm(mh @ hu),
            np.linalg.norm(mh.T @ hd),
            *(abs(np.linalg.norm(t) - 1) for t in (v, hu, hd)),
        ),
        gaps=[gu, gd, gh],
        up=us,
        down=ds,
        mixing=abs(ckm),
        j=quartet.imag,
        leakage=leak,
        alignment=np.linalg.norm(gram @ basis - np.linalg.norm(yd) ** 2 * basis),
        doublets=np.linalg.svd(all_down, compute_uv=False),
    )


if __name__ == "__main__":
    for key, p in json.loads((ROOT / "a17_points.json").read_text()).items():
        print(key, evaluate(p))


def up_lock(point):
    """Selected F equations are *exactly* linear homogeneous in the 27 entries."""
    data = json.loads((ROOT / "a17_input.json").read_text())
    v = np.array(point["v"][0]) + 1j * np.array(point["v"][1])
    neutral = fields(data, data["neutral"], v)
    frozen = ("b", "d", "C0", "C2")
    rows = [
        k for k in neutral if k not in (*frozen, "a", "A0", "B0", "D0", "X1", "B1", "D1", "F2", "g")
    ]

    def slices(names):
        n = sum(data["shape"][k] for k in names)
        return fields(data, names, np.arange(n)), n

    row, n = slices(rows)
    col, m = slices(frozen)
    mat = np.zeros((n, m), complex)
    for term in data["W"]:
        names = term.split()
        if not set(names).intersection(rows):
            continue
        (locked,) = set(names).intersection(frozen)
        assert names.count(locked) == 1
        _, entries = data["tensors"][term]
        for output in set(names).intersection(rows):
            for *indices, c in entries:
                at = dict(zip(names, indices, strict=True))
                i = row[output][at.pop(output)]
                j = col[locked][at.pop(locked)]
                mat[i, j] += c * np.prod([neutral[k][t] for k, t in at.items()])
    return mat.shape, np.linalg.svd(mat, compute_uv=False)[-1]
