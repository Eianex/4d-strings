# ruff: noqa: E501, E741
"""Order-3 R symmetries of T3 on the fields kept by a gauge Z3 or Z2 that forbids proton decay, with the K condition inside the integer search (task t3-proton).

KERNELS: list of [name, [positions of the neutral fields kept, D = 0 possible], ...] from t3_proton_kernels.py.  Same search as t3_small_scan.py (Scan.write, t3_small_two.c: all 3^16 R characters, N >= 0,
order 9 on the whole lattice included, at most MOST conditions, at most COLOUR coloured pairs, every pair with a mass from W or K); one set per orbit of the hidden Weyl group; D = 0 on the torus with full rank; content, classes, Yukawa ranks
and operators again with k_masses (t3_proton_rules.py).
Run: python FILE KERNELS.json NAME BINARY SCRATCH MOST COLOUR OUT.json
"""

import json
import subprocess
import sys
import time
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model, hnf, rep
from t2_vacuum_scan import coords
from t3_point_exact import WEIGHT
from t3_point_index import orbits
from t3_proton_rules import rules
from t3_small_scan import Scan
from t3_vacuum_two import dot, nullp


def write(s, idx, path):
    """Input of t3_small_two.c with every order-3 R character of the lattice of the kernel (order 9 on the whole lattice included): in each class of the kernel only differences of fields enter."""
    m, T, sm = s.m, s.T, s.sm
    f = [m.v[T.ne[i]] for i in idx]
    h = hnf([*f, *m.R, m.W, *sm])
    roots = [c for r in s.roots if (c := coords(h, r)) is not None]
    base, w = [coords(h, r) for r in [*m.R, *sm]], coords(h, m.W)
    b = next((x for x in nullp(base, len(h), 3) if dot(x, w, 3)), None)
    if b is None:
        return None
    b = b if dot(b, w, 3) == 1 else [2 * x % 3 for x in b]
    cols, size, kind = [*(coords(h, x) for x in f), *roots], [len(f), len(roots)], []
    for z in range(len(s.names)):
        lab = {}
        for k in range(4):
            for v in s.blocks[4 * z + k]:
                lab.setdefault(rep(h, v), [[], [], [], []])[k].append(v)
        for q in lab.values():
            v0 = next(v for x in q for v in x)
            kind.append(z)
            size += [len(x) for x in q]
            cols += [coords(h, [p - r for p, r in zip(v, v0, strict=True)]) for x in q for v in x]
    c, sel, piv = np.array(cols), [], []
    n = len(f)
    for z in nullp([*base, w], len(h), 3):
        r = (c @ np.array(z)) % 3
        q = r[:n].copy()
        for k, y in piv:
            q = (q - q[k] * y) % 3
        if q.any():
            k = int(np.flatnonzero(q)[0])
            piv.append((k, q * q[k] % 3))
            sel.append(r)
    a = np.array([*sel, (c @ np.array(b)) % 3], np.int16)
    path.write_text(f"{len(sel)} {len(cols)} {len(size)}\n" + " ".join(map(str, kind)) + "\n" + " ".join(map(str, size)) + "\n" + "\n".join(" ".join(map(str, r)) for r in a.tolist()) + "\n")
    return a[:, :n]


def sets(s, idx, binary, box, most, colour, seen, gram):
    a = write(s, idx, box)
    if a is None:
        return [], "W is trivial on the kernel", 0, 0
    p = subprocess.run([binary, str(box), str(s.T.k), "0", str(most), str(colour)], capture_output=True, text=True, check=True)
    rows = [l.split() for l in p.stdout.splitlines()]
    out, off = [], 0
    if rows:
        dg = np.array([[ord(c) - 48 for c in r[0]] for r in rows], np.int16)
        on = np.zeros((len(rows), len(s.T.ne)), bool)
        on[:, idx] = (dg @ a[:-1] + a[-1]) % 3 == 0
        k = orbits(on, gram, s.T.t.astype(float))
        for i in np.unique(k, axis=0, return_index=True)[1]:
            key = tuple(k[i].tolist())
            if key in seen:
                continue
            seen.add(key)
            al = s.T.alive(on[i])
            if al is None:
                off += 1
                continue
            S = [s.T.ne[j] for j in al]
            if s.m.generates_w(S)[0]:
                continue
            v = km.table_model(s.m, S)
            q = v.pairs()
            if any(r["massless in W"] > r["mass from K"] for r in q.values()):
                continue
            c = {x: r["massless in W"] for x, r in q.items()}
            y = sorted(rules(v, True), key=lambda x: -x["up"][0] - x["down"][0] - x["lepton"][0])
            out.append({"N": int(rows[i][5]), "S": S, "sources": len(s.m.generates_w(S)[1]), "content": c, "weight": sum(WEIGHT.get(x, 9) * n for x, n in c.items()), "rules": y[:4]})
    return out, p.stderr.strip(), len(rows), off


if __name__ == "__main__":
    m, t0 = Model(km.DATA / "t3_vacuum_table.json.gz"), time.time()
    s, seen, out = Scan(m), set(), []
    gram = s.T.q @ s.T.q.T
    d = dict(json.loads(Path(sys.argv[1]).read_text()))
    ker = [x for k, l in d.items() if k.startswith(sys.argv[2]) for x in l]
    for n, idx in enumerate(sorted(ker, key=lambda x: -len(x))):
        new, err, raw, off = sets(s, idx, sys.argv[3], Path(sys.argv[4]) / "scan.in", sys.argv[5], sys.argv[6], seen, gram)
        out += [r | {"kernel": n} for r in new]
        print(n, len(idx), err, "| rows", raw, "no D = 0", off, "| new sets", len(new), "total", len(out), round(time.time() - t0), "s", flush=True)
        for r in sorted(new, key=lambda r: r["weight"])[:3]:
            y = r["rules"][0] if r["rules"] else {}
            print("    ", r["content"], len(r["S"]), "sources", r["sources"], "N", r["N"], {k: y.get(k) for k in ("up", "down", "lepton")}, {k: tuple(z.values()) for k, z in y.get("ops", {}).items()}, flush=True)
        Path(sys.argv[7]).write_text(json.dumps(out))
