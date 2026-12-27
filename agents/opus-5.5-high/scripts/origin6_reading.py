# ruff: noqa: E501, E741, E731
r"""Reading of the D = 6 limits of T3 (task origin-6, parts 2, 4, 5).

anomalies : D = 6 quartic law sum_H (p.z)^4 - sum_V (p.z)^4 = z^2 S(z) / 2 - 6 z^4, S = sum_H (p.z)^2 - sum_V (p.z)^2 (hypermultiplets with both signs), and at every fixed
            point the D = 4 law  A3(z) = z^2 T.z / 4 with (localised + 1/4 of the bulk multiplets that survive there).
families  : N_f = localised + bulk / 4 for each fixed point; the model has N = sum_f N_f.  With the same D = 6 string and the same kinds of points, no Wilson line gives 4 N_f and one
            Wilson line 2 (N_f + N_g).
running   : S(a) / a^2 for colour, weak force and hypercharge = coefficient of the power running.
eight     : the second plane (a triple of sector 2) opened at the same time: Gamma_8 = null 4-plane quotient.
yukawas   : cubic couplings Q u H and Q d H of T3 with the place of each field (I = interior, F = fixed point).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import origin6_lattice as la
from origin6_lattice import SIG, from_pari, integral, pari, to_pari
from origin6_limit import ade, gram, key, rational_kernel, supercurrent, t3
from origin6_other_models import families


def six_law(m, d, rng):
    L = d["left"]
    H, V, z = d["hyper"] @ L, d["gauge"] @ L, rng.normal(size=(30, 20))
    s = lambda n: ((H @ z.T) ** n).sum(0) / 4 - ((V @ z.T) ** n).sum(0)
    z2 = (z * z).sum(1)
    return float(np.abs(s(4) - z2 * s(2) / 2 + 6 * z2**2).max())


def running(m, d):
    q = (d["hyper"] @ d["q"])[:, :22] @ m.sm.T
    v = (d["gauge"] @ d["q"])[:, :22] @ m.sm.T
    return [round(float(((q[:, i] ** 2).sum() / 4 - (v[:, i] ** 2).sum()) / (m.sm[i] @ m.sm[i])), 3) for i in (0, 2, 3)]


def point_law(m, p):
    f = np.linalg.svd(m.P)[2][len(m.P) :]
    n = len(f)
    lo = (p["loc"][:, :22] if len(p["loc"]) else np.zeros((0, 22))) @ f.T
    bu = p["bulk"][:, :22] @ f.T
    cube = lambda v: np.einsum("ai,aj,ak->ijk", v, v, v)
    t = lo.sum(0) + bu.sum(0) / 4
    s = np.einsum("ij,k->ijk", np.eye(n), t)
    return float(np.abs(cube(lo) + cube(bu) / 4 - (s + s.transpose(0, 2, 1) + s.transpose(2, 1, 0)) / 12).max()), float(np.linalg.norm(t))


def embeddings(m, seeds):
    """{(group of D = 6, S / a^2 of colour, weak, Y, N_f of the four points without order): null plane}."""
    out, times = {}, Counter()
    for s in range(seeds):
        for z in m.null_planes(12, s, 1 + s % 4):
            d = m.limit(z)
            k = d["group"], tuple(running(m, d)), tuple(sorted(read(m, d)["N_f (Q, u, d, l, e)"]))
            out.setdefault(k, z)
            times[k] += 1
    return out, times


def options(ns):
    """Family numbers from the same D = 6 string: four equal points, or two and two."""
    full = [n[0] if len(set(n)) == 1 else None for n in ns]
    if None in full:
        return None
    return sorted({4 * a for a in full} | {2 * (a + b) for a in full for b in full} | {sum(full)})


def read(m, d):
    pts = m.points(d)
    ns = [tuple(float(a + b / 4) for a, b in zip(families(m.count(p["loc"])), families(m.count(p["bulk"])), strict=True)) for p in pts]
    laws = [point_law(m, p) for p in pts]
    return {"N_f (Q, u, d, l, e)": ns, "local law": max(x[0] for x in laws), "possible N": options(ns), "group dimension at the points": [22 - len(m.P) + len(p["gauge"]) for p in pts]}


def joined(b, x):
    """Parent lattice Gamma_x of la, for any order of x."""
    xx = np.r_[np.zeros(22), x]
    pr = (b * SIG) @ xx
    n = next(k for k in (2, 3, 6) if np.abs(pr * k - np.round(pr * k)).max() < 1e-6)
    gen = np.vstack([la.kernel_mod(integral(pr * n), n) @ b, xx])
    c = integral(np.linalg.solve(b.T, gen.T) * n)
    p = ((c.astype(object) @ from_pari(pari.qflll(to_pari(c), 1))).T.astype(float) / n) @ b
    p = p[np.abs(p).max(1) > 1e-9]
    la.unimodular(p, SIG)
    return p


def null_plane(g, seed):
    rng = np.random.default_rng(seed)
    while True:
        v = rng.integers(-2, 3, size=(40000, len(g)))
        v = v[(((v @ g) * v).sum(1) == 0) & (np.abs(v).max(1) > 0)]
        for i in range(min(len(v), 50)):
            for j in np.nonzero(v @ g @ v[i] == 0)[0]:
                if np.linalg.matrix_rank(v[[i, j]]) == 2:
                    k = pari.matkerint(to_pari(v[[i, j]]))
                    return from_pari(pari.matkerint(k.mattranspose())).T.astype(int)


def eight(m, seed=0):
    """Open the plane of the six pairs and the plane of a neutral triple of sector 2 at once and read the D = 8 string."""
    s = supercurrent()
    for c in la.classes([v for v in m.fields if np.abs(v[:22] @ m.sm.T).max() < 1e-6]).values():
        c = np.array(c)
        y = c[0, 22:]
        w = np.array([y + a for a in s if abs(y @ a + 1) < 1e-6])
        if len(w) == 3 and abs(y @ m.x) < 1e-6 and np.abs(w @ m.W.T).max() < 1e-6 and np.abs(w @ m.x).max() < 1e-6:
            ks = {key(v[:22]) for v in c}
            tri = next(((a[:22], b[:22]) for a in c for b in c if key(-a[:22] - b[:22]) in ks and np.abs(m.P @ np.array([a[:22], b[:22]]).T).max() < 1e-6), None)
            if tri:
                break
    p = joined(joined(m.b, m.x), y)
    pad = lambda a, b: np.vstack([np.c_[a, np.zeros((len(a), 9))], np.c_[np.zeros((len(b), 22)), b]])
    w1 = np.array([m.W[0] - m.W[1], m.W[1] - m.W[2]])
    Z = []
    for a, b in ((m.P, w1), (np.array(tri), w[:2])):
        span = pad(a, b)
        I = rational_kernel(p @ np.linalg.svd(span)[2][len(span) :].T) @ p
        Z.append(null_plane(gram(I), seed) @ I)
    cut = np.vstack([*Z, np.c_[np.zeros((2, 22)), [m.x, y]]])
    a = from_pari(pari.matkerint(to_pari(integral((p * SIG) @ cut.T).T))).T.astype(float) @ p
    f = np.linalg.svd(np.vstack([m.x, y, w1, w[:2]]))[2][6:]
    k = a[:, 22:] @ f.T
    q = from_pari(pari.qflllgram(to_pari(integral((gram(a) + 2 * k @ k.T) * 360)), 4)[1]).T.astype(float) @ a
    k, g = q[:, 22:] @ f.T, gram(q)
    c = from_pari(pari.qfminim(to_pari(integral((g + 2 * k @ k.T) * 360)), 3 * 360, None, 0)[2]).T.astype(int)
    c = np.vstack([c, -c])
    kk = ((c @ k) ** 2).sum(1)
    l2 = ((c @ g) * c).sum(1) + kk
    ev, e = np.linalg.eigh(g + k @ k.T)
    left = e[:, ev > 1e-6] * np.sqrt(ev[ev > 1e-6])
    fermion = int(((l2 < 1e-6) & (np.abs(kk - 1) < 1e-6)).sum()) // 2
    return {"rank": left.shape[1], "right": len(q) - left.shape[1], "det": int(pari.matdet(to_pari(g))), "group": ade(c[(np.abs(l2 - 2) < 1e-6) & (kk < 1e-6)] @ left), "free fermions left": fermion,
            "broken directions": len(m.P) + 2, "SM neutral": bool(np.abs(np.vstack([m.P, tri]) @ m.sm.T).max() < 1e-6)}


def yukawas(m):
    """Counter of the places (Q, antiquark, Higgs) of the allowed cubic couplings; right parts are added, G adds nothing at degree three."""
    J = m.J
    f = [v for v in m.fields if v @ J > 0]
    q = np.array([v[:22] for v in f])
    lab = np.round(q @ m.sm.T, 3)
    place = ["F" if abs((v[22:] @ m.x) % 1 - 0.5) < 1e-6 else "I" for v in f]
    pos = {}
    for i, v in enumerate(q):
        pos.setdefault(key(v), []).append(i)
    # colour label of the doublets that make the families
    sets = {}
    for name, y in (("up", 2 / 3), ("down", 1 / 3)):
        out = Counter()
        for i in range(len(f)):
            if abs(lab[i][2]) == 1 and abs(abs(lab[i][3]) - 1 / 6) < 0.01 and tuple(np.abs(lab[i][:2])) == (0, 1) and lab[i][2] == 1:
                s = np.sign(lab[i][3])
                for j in range(len(f)):
                    if abs(lab[j][2]) < 0.01 and np.abs(lab[i][:2] + lab[j][:2]).max() < 0.01 and abs(lab[j][3] + s * (y if name == "up" else -y)) < 0.01:
                        for k in pos.get(key(-q[i] - q[j]), []):
                            r = f[i][22:] + f[j][22:] + f[k][22:]
                            if np.abs(r[:6]).max() < 1e-6 and np.abs(r[6:] - np.sign(r[6])).max() < 1e-6:
                                out[place[i] + place[j] + place[k]] += 1
        sets[name] = dict(out)
    return sets


def flat(m):
    """(products of the six currents, products of p_i with roots larger than allowed, roots left, neutral)."""
    g = np.round(m.P @ m.P.T).astype(int)
    r = m.roots[:, :22]
    diff = [np.abs(r - s * a - t * b).sum(1).min() < 1e-6 for i, a in enumerate(m.P) for b in m.P[:i] for s in (1, -1) for t in (1, -1)]
    return bool((g == 2 * np.eye(len(g))).all()), any(diff), ade(r[np.abs(r @ m.P.T).max(1) < 1e-6]), bool(np.abs(m.P @ m.sm.T).max() < 1e-6)


if __name__ == "__main__":
    m = t3()
    print("orthogonal currents, a root between two of them, roots left in D = 4, neutral:", flat(m))
    print("cubic couplings by place:", yukawas(m))
    print("two planes:", eight(m))
    found, times = embeddings(m, int(sys.argv[1]) if len(sys.argv) > 1 else 40)
    rows = []
    for k, z in sorted(found.items()):
        d = m.limit(z)
        r = read(m, d)
        rows.append({"group": k[0], "n_V": d["n_V"], "n_H": d["n_H"], "tachyons": d["tachyons"], "S/a^2": k[1], **r, "quartic law": six_law(m, d, np.random.default_rng(0)), "times": times[k], "plane": z.tolist()})
        print({a: b for a, b in rows[-1].items() if a != "plane"})
    if len(sys.argv) > 2:
        Path(sys.argv[2]).write_text(json.dumps(rows))
