# ruff: noqa: E501
"""Second code for 28:666: spectrum sums, baryon triality and D = 0, from the plain numbers of data/m8_fields.json (numpy and scipy only).

The gauge algebra is built without cocycles: every massless field is in a minuscule multiplet, where all simple raising operators can be
taken with entries 1; the other roots follow from commutators. D = 0 with the 22 Cartan charges, all roots and the Fayet-Iliopoulos term.
Run: python FILE data/m8_fields.json
"""

import itertools
import json
import sys
from fractions import Fraction as Fr

import numpy as np
from scipy.optimize import least_squares

d = json.load(open(sys.argv[1]))
G = np.array(d["gram of L'"], float)
T = np.linalg.cholesky(np.linalg.inv(G))                                       # p in an orthonormal frame
lab = np.array(d["fields"], int)
k, lab = lab[:, 0], lab[:, 1:]
P = lab[:, :22] @ T / 36
R = np.array(d["roots (36 a.b_j)"]) @ T / 36
h = np.array(d["halves (36 h.b_j): colour 1, colour 2, weak 1, weak 2"]) @ T / 36
Y = np.array(d["Y (Y.b_j)"]) / d["Y unit"] @ T
n = len(P)
u = [Fr(t) for t in d["triality u"]]


def chi(x, u=u):
    return sum(a * int(b) for a, b in zip(u, x, strict=True)) % 3


# ---------------------------------------------------------------- spectrum
assert np.allclose((P**2).sum(1), 2) and np.allclose((R**2).sum(1), 2)
assert np.abs(P @ R.T).max() < 1 + 1e-6, "all minuscule"
tr = P.sum(0)
cub = np.einsum("ni,nj,nk->ijk", P, P, P)
gs = np.einsum("i,jk->ijk", tr, np.eye(22))
gs = gs + gs.transpose(1, 0, 2) + gs.transpose(1, 2, 0)
c = (cub * gs).sum() / (gs * gs).sum()
print("fields", n, "roots", len(R), "| cubic anomaly = c (T x 1) sym: c", round(c, 9), "x 12 =", round(12 * c, 6), "error", np.abs(cub - c * gs).max())
sm = np.stack([P @ (h[0] + h[2]), P @ (h[1] + h[3]), P @ (h[4] + h[5]), 6 * P @ Y], 1).round(6)
print("Y neutral on the halves", np.abs(h @ Y).max() < 1e-9, "Tr Y", round(float(P.sum(0) @ Y), 9), "k_Y", round(2 * float(Y @ Y), 6))

# ---------------------------------------------------------------- triality
ph = np.array([float(chi(x)) for x in lab])
assert np.abs(ph - ph.round()).max() < 1e-9
rl = np.array([float(chi(np.r_[a, np.zeros(9, int)])) for a in np.array(d["roots (36 a.b_j)"])])
hl = [chi(np.r_[a, np.zeros(9, int)]) for a in np.array(d["halves (36 h.b_j): colour 1, colour 2, weak 1, weak 2"])]
rel = [chi(x) for x in d["relations"]]
print("triality on the half roots", [str(t) for t in hl], "| on the supercurrent relations", {str(t) for t in rel}, "| on W", chi([0] * 28 + [6] * 3))
key = {}
for i, x in enumerate(lab[:, :22]):
    key.setdefault(tuple(x), []).append(i)
good, viol, near, hits = 0, 0, 0, np.zeros(n, int)
for i, j in itertools.combinations_with_replacement(range(n), 2):
    for q in key.get(tuple(-lab[i, :22] - lab[j, :22]), ()):
        if q < j:
            continue
        s = lab[[i, j, q]]
        if k[[i, j, q]].sum() % 6 == 0 and (s[:, 28:].sum(0) == 6).all():
            if (s[:, 22:28].sum(0) == 0).all():
                good += 1
                viol += (ph[i] + ph[j] + ph[q]) % 3 != 0
                hits[list({i, j, q})] += 1
            else:
                near += 1
print("cubic couplings", good, "violations", viol, "| forbidden only by P_R", near, "| control, one phase changed: violations", hits.max())
want = {"Q": (0, 1, 1, 1), "Q'": (1, 0, 1, 1), "u": (0, 1, 0, -4), "u'": (1, 0, 0, -4), "d": (0, 1, 0, 2), "d'": (1, 0, 0, 2), "L": (0, 0, 1, -3), "Hu": (0, 0, 1, 3), "e": (0, 0, 0, 6), "ebar": (0, 0, 0, -6)}
print("triality by type:", {a: {int(t): int(((sm == b).all(1) & (ph == t)).sum()) for t in range(3)} for a, b in want.items()})

# ---------------------------------------------------------------- algebra
gen = np.random.default_rng(3).normal(size=22)
pos = R[R @ gen > 0]
sim = np.array([a for a in pos if not any(np.abs(a - x - y).max() < 1e-6 for x in pos for y in pos)])
at = {tuple((36 * p @ np.linalg.inv(T)).round().astype(int)) + tuple(lab[i, 22:]) + (int(k[i]),): i for i, p in enumerate(P)}
back = np.linalg.inv(T) * 36


def simple(a):
    m = np.zeros((n, n))
    for i in np.flatnonzero(np.abs(P @ a + 1) < 1e-6):
        m[at[tuple(((P[i] + a) @ back).round().astype(int)) + tuple(lab[i, 22:]) + (int(k[i]),)], i] = 1
    return m


E = {tuple((a @ back).round().astype(int)): simple(a) for a in sim}
S = dict(E)
todo = list(E)
while todo:
    a = todo.pop()
    for b in S:
        s = tuple(np.add(a, b))
        if s in E or not any(np.abs(np.array(s) @ T / 36 - r).max() < 1e-6 for r in R):
            continue
        E[s] = E[a] @ S[b] - S[b] @ E[a]
        todo.append(s)
assert len(E) == len(pos)
Es = [m for m in E.values()]
# [E_a, E_a^+] = a.H on every root
err = max(np.abs(m @ m.T - m.T @ m - np.diag(P @ (np.array(a) @ T / 36))).max() for a, m in E.items())
print("simple roots", len(sim), "positive", len(E), "| [E, E+] = a.H error", err)

# ---------------------------------------------------------------- Standard Model singlets neutral under the triality
z = np.flatnonzero((np.abs(sm).max(1) < 1e-6) & (ph == 0))


def full(a):
    t = tuple((a @ back).round().astype(int))
    return E[t] if t in E else E[tuple(-x for x in t)].T


ups = [full(h[0]) + full(h[2]), full(h[1]) + full(h[3]), full(h[4]) + full(h[5])]
ops = [x[:, z] for q in ups for x in (q, q.T)]
_, s, vh = np.linalg.svd(np.vstack(ops))
null = vh[int((s > 1e-9).sum()):].T
B = np.zeros((n, null.shape[1]))
B[z] = null
print("neutral singlets", B.shape[1])
t = -tr / np.linalg.norm(tr)


def dterms(c):
    v = B @ (c[:B.shape[1]] + 1j * c[B.shape[1]:])
    e = np.array([np.vdot(v, m @ v) for m in Es])
    return np.r_[P.T @ np.abs(v)**2 - t, np.sqrt(2) * e.real, np.sqrt(2) * e.imag]


best = None
for seed in range(12):
    r = least_squares(dterms, np.random.default_rng(seed).normal(size=2 * B.shape[1]) * .15, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
    if best is None or r.cost < best.cost:
        best = r
    if best.cost < 1e-26:
        break
v = B @ (best.x[:B.shape[1]] + 1j * best.x[B.shape[1]:])
act = np.array([P[:, i] * v for i in range(22)] + [m @ v for m in Es] + [m.T @ v for m in Es])
s = np.linalg.svd(act, compute_uv=False)
s = np.r_[s, np.zeros(22 + len(R) - len(s))]
left = int((s < 1e-9 * s[0]).sum())
print("D^2", 2 * best.cost, "| generators left", left, "| smallest non-zero singular value", s[len(s) - left - 1] / s[0], "| fields on", int((np.abs(v) > 1e-6).sum()))
print("triality of the point: max |v| on charged fields", float(np.abs(v[ph != 0]).max()))
