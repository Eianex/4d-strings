# ruff: noqa: E501
"""551D40AD725A character 39 (task 551d-real): the U(1) left unbroken on the branch with (69,0) off.

The direction in the 14 U(1)s that no field of the 34-field support breaks; the charge under it of every state of the content (by type), of the 62 even singlets
and of the 66 odd singlets N. Consequences that need no draw: every F equation of a charged field vanishes on the branch at every order (all charged fields are off),
and a Majorana matrix of charged N has rank at most twice the smaller of the two charge classes.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE X.pkl OUT.json
"""
import json
import sys

import b565_walk as bk
import numpy as np
import real_551d as rl
import real_551d_mp as rm

d, m, p = rl.build(sys.argv[1], "Z0", "A0", 10, show=False)
q, tr, T = rm.integer_d(d)
keys = [str(a) for a in d["keys"]]
v0, _, at = rl.stored(d)
on = v0 != 0
for f in rl.FORCED:
    on[at[f]] = False
Q = np.asarray(d["Q"])
s, vt = np.linalg.svd(Q[on])[1:]
u = vt[-1]
c = bk.ce.pr.Vac(d["key"]).ru
allq = (np.asarray(c.q) @ T) @ u
unit = np.abs(allq[np.abs(allq) > 1e-9]).min()
ch = np.round(allq / unit).astype(int)
assert np.abs(allq / unit - ch).max() < 1e-9
by = {}
for t, ks in c.by.items():
    idx = [c.top[k] for k in ks]
    vals, cnt = np.unique(ch[idx], return_counts=True)
    by[t] = {int(a): int(b) for a, b in zip(vals, cnt, strict=True)}
even = {keys[i]: int(ch[d["ids"][i]]) for i in range(len(keys))}
odd = [c.neutral[k] for k in c.by["1"] if d["parity"][k]]
nq = ch[odd]
x = np.asarray(m.x)
xq = x @ np.array([even[k] for k in keys])
res = {"support": "the 38 fields of the old point without (69,0), (76,2), (59,2), (27,2)", "singular values of the charges of the support (the last one is zero: one U(1) unbroken)": s[-3:].tolist(),
       "unbroken direction in the basis of Q": np.round(u, 12).tolist(), "xi along it": float(u @ np.asarray(d["xi"])), "charge unit": float(unit),
       "charges by type of state (charge: number of states)": by, "types with a charged state": [t for t, z in by.items() if any(a != 0 for a in z)],
       "even singlets (the 62 fields) with charge": {k: z for k, z in even.items() if z}, "of them on in the support": [k for k, z in even.items() if z and on[at[k]]],
       "odd singlets N: number with charge +1, -1, 0": [int((nq == 1).sum()), int((nq == -1).sum()), int((nq == 0).sum())],
       "N exactly massless at every order while the U(1) is unbroken (difference of the two charge classes)": int(abs((nq == 1).sum() - (nq == -1).sum())),
       "every W monomial of the table is neutral": bool((xq == 0).all()),
       "W monomials linear in one charged field and with no other charged field (they would give its F equation a term on the branch)": int(((np.abs(x[:, [i for i, k in enumerate(keys) if even[k]]]).sum(1) == 1)).sum())}
print(json.dumps(res, indent=1))
json.dump(res, open(sys.argv[2], "w"), indent=1)
