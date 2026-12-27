# ruff: noqa: E501, E741
"""Order-3 R symmetries of T3 joined with one gauge Z2: every set of neutral fields that is stable (D = 0 on the torus), kept by both, with N >= 0 (task t3-point-a).

First the 873 kernels of gauge Z2s (Torus.kernels), then t3_point_two.c for each: characters with at most MOST conditions net of gauge identities.  Up to the
Weyl group of the hidden algebra (orbits of t3_point_index.py).  Content = what stays massless to every order.
Run: gcc -O3 -march=native -o BINARY t3_point_two.c;  python FILE TABLE BINARY SCRATCH_DIRECTORY MOST SECONDS OUT.json
"""

import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from t2_vacuum import Model
from t2_vacuum_scan import coords
from t3_point_exact import WEIGHT
from t3_point_index import orbits
from t3_vacuum_split import content_of
from t3_vacuum_two import Torus, dot, nullp

if __name__ == "__main__":
    m, t0, out, seen = Model(sys.argv[1]), time.time(), [], set()
    T, box = Torus(m), Path(sys.argv[3]) / "two.in"
    gram = T.q @ T.q.T
    kernels = T.kernels(2)
    for n, idx in enumerate(kernels):
        if time.time() - t0 > float(sys.argv[5]):
            print("stopped by time at kernel", n, "of", len(kernels))
            break
        h, w, rc = T.lattice(idx)
        b = next((x for x in nullp(rc, len(h), 3) if dot(x, w, 3)), None)
        if b is None:
            continue
        b = b if dot(b, w, 3) == 1 else [2 * x % 3 for x in b]
        z = nullp([*rc, w], len(h), 3)
        f = [coords(h, m.v[T.ne[i]]) for i in idx]
        g = [c for c in (coords(h, r) for r in T.hidden) if c is not None]
        box.write_text(f"{len(z)} {len(f)} {len(g)}\n" + "".join(" ".join(str(dot(a, x, 3)) for x in f + g) + "\n" for a in [*z, b]))
        rows = subprocess.run([sys.argv[2], str(box), str(T.k + 1), sys.argv[4], "0", str(T.k)], capture_output=True, text=True, check=True).stdout.splitlines()
        if not rows:
            continue
        mat = np.array([[dot(a, x, 3) for x in f] for a in [*z, b]], np.int16)
        dg = np.array([[ord(c) - 48 for c in l[: len(z)]] for l in rows], np.int16)
        on = np.zeros((len(rows), len(T.ne)), bool)
        on[:, idx] = (dg @ mat[:-1] + mat[-1]) % 3 == 0
        k = orbits(on, gram, T.t.astype(float))
        for i in np.unique(k, axis=0, return_index=True)[1]:
            key = tuple(k[i].tolist())
            if key in seen:
                continue
            seen.add(key)
            al = T.alive(on[i])
            S = [T.ne[j] for j in al] if al is not None else []
            if not S or m.generates_w(S)[0]:
                continue
            c = {a: x for a, x in content_of(m, S).items() if x}
            out.append({"kernel": n, "S": S, "sources": len(m.generates_w(S)[1]), "content": c, "weight": sum(WEIGHT[a] * x for a, x in c.items())})
        print(n, len(rows), len(out), round(time.time() - t0), "s", flush=True)
        Path(sys.argv[6]).write_text(json.dumps(out))
