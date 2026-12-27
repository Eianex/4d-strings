# ruff: noqa: E501, E741, E731
"""Which order-3 R symmetries of T3 leave at least as many D-flat directions as F conditions (task t3-point-a).

chi of order 3 with chi(W) != 1.  S = neutral fields with chi = 1, sources = those with chi = chi(W).  N = (|S| - 16 - roots of class 1) - (sources - roots of the
class of W): flat directions minus F conditions when the hidden group is completely broken.  N does not depend on coefficients nor on degrees.  N < 0: no vacuum with exactly
that symmetry for generic coefficients.  All 3^16 characters by t3_point_index.c; one per orbit of the hidden Weyl group (hash of refined inner products); then the
torus part of D = 0 with full rank (Torus.alive).
Run: python FILE TABLE BINARY SMALLEST_N OUT.json
"""

import json
import subprocess
import sys
import time
from collections import Counter

import numpy as np
from t2_vacuum import Model
from t3_vacuum_exotics import columns
from t3_vacuum_two import Torus

P = 1000003


def orbits(on, gram, t, block=20000):
    """Hash of each row (set of fields) that does not change under the hidden Weyl group."""
    g = (np.round(gram * 36).astype(np.int64) * 7919 % 10007) ** 2 % 10007
    out = []
    for s in range(0, len(on), block):
        o = on[s : s + block].astype(float)
        x = o * (t * 131)
        for _ in range(3):
            x = o * ((x @ g + 17 * x) % P)
        out.append(np.c_[o.sum(1), x.sum(1), (x * x % P).sum(1), (x * (x * x % P) % P).sum(1)].astype(np.int64))
    return np.concatenate(out)


if __name__ == "__main__":
    m, t0 = Model(sys.argv[1]), time.time()
    names, size, mat = columns(m)
    path = sys.argv[4] + ".in"
    with open(path, "w") as f:
        f.write(f"{len(mat) - 1} {len(mat[0])} {len(size)}\n" + " ".join(map(str, size)) + "\n" + "\n".join(" ".join(map(str, r)) for r in mat) + "\n")
    T = Torus(m)
    raw = path + ".raw"
    with open(raw, "w") as f:
        print(subprocess.run([sys.argv[2], path, str(T.k + 1), str(T.k), sys.argv[3]], stdout=f, stderr=subprocess.PIPE, text=True, check=True).stderr)
    v = np.fromfile(raw, sep=" ").reshape(-1, 7 + len(names))
    n = len(mat) - 1
    dig = (v[:, :1].astype(np.int64) // 10 ** np.arange(n - 1, -1, -1) % 10).astype(np.int16)  # sixteen digits: exact in double precision
    X = v[:, 1:].astype(np.int16)
    del v
    a = np.array(mat, dtype=np.int16)[:, : size[0]]
    on = np.concatenate([(dig[s : s + 50000] @ a[:-1] + a[-1]) % 3 == 0 for s in range(0, len(dig), 50000)])
    key = np.c_[orbits(on, T.q @ T.q.T, T.t.astype(float)), X]
    _, ix, mult = np.unique(key, axis=0, return_index=True, return_counts=True)
    print("characters", len(on), "orbits", len(ix), round(time.time() - t0), "s", flush=True)
    out = []
    for i, k in zip(ix, mult, strict=True):
        al = T.alive(on[i])
        if al is not None:
            out.append({"N": int(X[i, 5]), "counts": X[i, :5].tolist(), "massless": X[i, 6:].tolist(), "orbit": int(k), "S": [T.ne[j] for j in al], "all on": len(al) == int(on[i].sum())})
    print("orbits with the torus part of D = 0 and full rank", len(out), round(time.time() - t0), "s")
    print("massless pairs in the order e f H (1,2)_0 u t d Q")
    for (x, n, b), c in sorted(Counter((tuple(o["massless"]), o["N"], o["all on"]) for o in out).items(), key=lambda x: (sum(x[0][0]), -x[0][1])):
        print(x, "N", n, "all fields on" if b else "some fields off", c)
    json.dump(out, open(sys.argv[4], "w"))
