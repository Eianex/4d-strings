"""Smooth one-loop masses of the scalars of Z6-I models, four points of tau (task z6i-stability).

The 23 points of e6_z6i_masses are replaced by the four of NODES. The weights are fitted to the 44
different scalars of row 3 (all sectors, 23 points): leaving one group of sectors out, the error
is 0.20 (typical) and 0.56 (largest). The rule with three points gives a second value.
Fast lattice sums of e6_z6i_fast. Values are kept in OUT/K{ROW}_{GROUP}.json after each point.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE weights | ROW GROUP ... |
     poles ROW ...     (ROW = Y169)
"""

import json
import pickle
import sys
import time
from pathlib import Path

import e6_z6i_fast as fa
import e6_z6i_masses as ms
import e6_z6i_rank as rk
import e6_z6i_states as st
import e6_z6i_su4 as su
import e6_z6i_twopoint as tp
import numpy as np

G24 = tp.G24
TMP = Path("/tmp/z6i-stability")
NODES = (8, 13, 16, 21)
FAC = -3 / (4 * np.pi**4)
W4 = np.array([.34041, .57499, -.25087, .38133])
W3 = np.array([.30779, .3067, .36657])                       # points 8, 13, 21


def weights():
    v, y = [], []
    for name in ("0.0", "1.0", "1.1", "2.0", "3.0", "3.1"):
        d = pickle.loads((TMP / f"G3_{name}.pkl").read_bytes())
        g = np.array([d[i] for i in range(23)])
        t = ms.integrate(g, ms.nodes())[0]
        on = np.unique(np.round(t, 1), return_index=True)[1]
        v.append(g.real[:, on])
        y.append(t[on])
    v, y = np.hstack(v) * FAC, np.concatenate(y) * FAC
    for s in (NODES, (8, 13, 21)):
        w = np.linalg.lstsq(v[list(s)].T, y, rcond=None)[0]
        print(s, w.round(5).tolist(), "rms", np.sqrt(((v[list(s)].T @ w - y)**2).mean()))


def integral(row):
    """The same model with delta moved by a lattice vector so that h.delta is an integer (the
    phases of e6_z6i_even need it); the torsion that gives the same massless states is kept."""
    h, d = (np.array(row[k]) / 216 for k in ("216 h", "216 delta"))
    if abs(h @ G24 @ d % 1) < 1e-6 or abs(h @ G24 @ d % 1 - 1) < 1e-6:
        return row
    want = rk.signature(st.Model(row))
    base = np.array(su.split_of(row)[2])
    rng = np.random.default_rng(2)
    for _ in range(2000):
        v = d + rng.integers(-1, 2, len(base)) @ base
        x, n = h @ G24 @ v, v @ G24 @ v
        if abs(x - round(x)) < 1e-6 and abs((n - d @ G24 @ d) / 2 % 1) < 1e-6:
            for eps in (0, 1):
                new = {**row, "216 delta": np.round(216 * v).astype(int).tolist(), "eps": eps}
                if rk.signature(st.Model(new)) == want:
                    return new
    raise ValueError("no such shift")


def run(row, names):
    for m in (tp, ms, su):
        m.TMP = TMP
    fa.use(closed=True)
    old = su.row_of
    new = integral(old(row))
    su.row_of = lambda i: new
    q = TMP / f"q{row}.pkl"
    if not q.exists() or pickle.loads((TMP / f"spec{row}.pkl").read_bytes())["row"][
            "216 delta"] != new["216 delta"]:
        su.build(row)
    su.row_of = old
    S = None
    for name in names:
        out = TMP / f"K{row}_{name}.json"
        done = json.loads(out.read_text()) if out.exists() else {"values": {}}
        if len(done["values"]) == len(NODES):
            continue
        if S is None:
            t = time.time()
            S = tp.Setup(row)
            S.row = row
            fa.structure(S)
            print(row, "reps", len(S.reps), "structure", round(time.time() - t), "s", flush=True)
        t = time.time()
        a, k = (int(x) for x in name.split("."))
        if not any(r[0] == 0 for (_, _, r) in S.d["states"][a, k]):
            print(row, name, "no scalars")
            out.write_text(json.dumps({"values": {str(i): [] for i in NODES}, "fields": []}))
            continue
        fields, func = ms.group(S, name)
        done["fields"] = [{"x": tp.sc.euclid(tp.sc.proj(f[0]))[0].tolist(), "r": f[1].tolist(),
                           "n": int(f[3])} for f in fields]
        if "defects" not in done:
            done["defects"] = fa.defects(func)
            assert max(done["defects"]) < 1e-8, done["defects"]
        for i in NODES:
            if str(i) in done["values"]:
                continue
            x, y, _ = ms.nodes()[i]
            tau = complex(x, y)
            done["values"][str(i)] = (FAC * ms.zint(lambda z, tau=tau, func=func: func(z, tau),
                                                  tau).real).tolist()
            out.write_text(json.dumps(done))
        v = np.array([done["values"][str(i)] for i in NODES])
        print(row, name, len(fields), "fields, defect", f"{max(done.get('defects', [0])):.0e}",
              (W4 @ v).round(1).tolist(), round(
            time.time() - t), "s", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "weights":
        weights()
    elif sys.argv[1] == "poles":
        import e6_z6i_poles as po
        po.TMP = TMP
        for i in sys.argv[2:]:
            po.main(i)
    else:
        run(sys.argv[1], sys.argv[2:])
