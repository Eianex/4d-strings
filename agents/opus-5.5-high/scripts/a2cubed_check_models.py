# ruff: noqa: E501
"""Independent spectra of the a2cubed three-family models (task a2cubed-check).

Input: only the definitions of the author (blocks, code, nu, h, s, frame a, b, w, F). The author fixes neither
the name of the two rotated planes (r1 <-> r2, which is phi -> phi^-1 on the right), nor my torsion label, nor the
lift on the third plane (h + c r3); so every row gives 2 x 3 x 3 models and all are listed.
Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE DEFINITIONS.json ROWS [full]
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import numpy as np
from a2cubed_check_engine import G18, Model, U, a2cubed_right
from a2cubed_check_left import Left, memory

FAM = {
    (0, 1, 1, 1): "Q",
    (1, 0, 0, -4): "u",
    (1, 0, 0, 2): "d",
    (0, 0, 1, -3): "L",
    (0, 0, 0, 6): "e",
}


def glue_vectors(lat):
    """r1, r2 (nu = -1) and r3 (nu = +1, in I x Q) of norm 2/3 mod 2, orthogonal mod 1."""
    reps = {}
    for c in itertools.product(range(3), repeat=len(lat.words)):
        w = np.array(c, int) @ lat.words % 3
        v = lat.word(w) if len(lat.words) else np.zeros(22)
        key = tuple(np.round(3 * lat.ip(lat.Ls, v)).astype(int) % 3)
        reps.setdefault(key, v)
    key = lambda v: tuple(int(x) for x in np.round(3 * lat.ip(lat.Ls, v)).astype(int) % 3)  # noqa: E731
    assert len(reps) == 27
    ok = [v for k, v in reps.items() if any(k) and round(3 * lat.ip(v, v)) % 6 == 2]
    neg = [v for v in ok if key(v @ lat.nu) == key(-v)]
    pos = [v for v in ok if key(v @ lat.nu) == key(v)]
    assert (len(neg), len(pos)) == (4, 2)
    r1 = neg[0]
    r2 = next(v for v in neg if round(3 * lat.ip(v, r1)) % 3 == 0)
    r3 = 2 * (pos[0] + pos[0] @ lat.nu)
    assert key(r3) == key(pos[0])
    return np.array([r1, r2, r3])


def load(path, row):
    d = json.load(open(path, encoding="utf8"))
    m = next(v for k, v in d.items() if isinstance(v, list) and len(v) > 20)[row]
    c = d["cases"][str(m["case"])]
    lat = Left(c["blocks"], c["code"], c["perm"], c["sign"])
    assert lat.det == 27
    return m, lat, np.array(c["432 chi"]) / 432


def key_of(m, *names):
    return next(np.array(m[n], float) / 432 for n in names if n in m)


class Spectrum:
    """Massless spectrum of a Model, with exact integer charges in 22 coordinates over U."""

    def __init__(self, model):
        self.m, self.lat = model, model.lat
        self.grav = Counter()
        self.chiral, self.vectors = Counter(), Counter()
        self.sector_of = defaultdict(Counter)
        zero = (0,) * 22
        left, right = Counter(), Counter()
        self.spectrum = model.spectrum()
        for g, (st, gr) in self.spectrum.items():
            for (q, r), n in st.items():
                if r[0] == -3:
                    left[q] += n
                    self.sector_of[g][q] += n
                elif r[0] == 3:
                    right[tuple(-x for x in q)] += n
                elif abs(r[0]) == 6:
                    self.vectors[r[0], q, g] += n
            for (q, r), n in gr.items():
                assert q == zero
                self.grav[r[0]] += n
        assert left == right, "CPT"
        self.left = left
        up = Counter()
        for (r0, q, _), n in self.vectors.items():
            if r0 == 6:
                up[q] += n
        self.gauge = up  # charge -> number; the zero charge counts the rank
        self.susy = Fr(self.grav[-3], self.grav[-6])
        self.chiral = left - up if self.susy == 1 else left
        if self.susy == 1:
            assert all(left[q] >= n for q, n in up.items()), "gauginos"
        self.gram = np.round(self.lat.gram).astype(object)

    def dots(self, x):
        """x.q for all left-handed charges (x float vector), as an array."""
        q = np.array(list(self.chiral), float) / U
        return q @ self.lat.gram @ x


def content(sp, fr, table=None):
    """{(l1, l2, 2T, 6Y): number} over highest weights of SU(3) x SU(2), left-handed."""
    a, b, w, f = fr
    lat, out = sp.lat, Counter()
    t = sp.chiral if table is None else table
    q = np.array(list(t), float) / U
    lab = np.stack([2 * lat.ip(q, x) for x in (a, b, w)], 1)
    y = 6 * lat.ip(q, f) - 4 * lab[:, 0] - 2 * lab[:, 1] - 3 * lab[:, 2]
    assert np.abs(lab - np.round(lab)).max(initial=0) < 1e-4
    raw = Counter()
    for k, yy, n in zip(np.round(lab).astype(int).tolist(), y, t.values(), strict=True):
        raw[*k, round(float(yy), 3)] += n
    # peel highest weights: subtract characters
    mult = {}
    while raw:
        top = max(raw, key=lambda k: (k[0] + k[1], k[2], k[0]))
        n = raw[top]
        assert n > 0 and min(top[:3]) >= 0, (top, n)
        mult[top] = n
        for wt, c in character(top[0], top[1], top[2]).items():
            k = (*wt, top[3])
            raw[k] -= n * c
            assert raw[k] >= 0
            if not raw[k]:
                del raw[k]
    for k, n in mult.items():
        out[tuple(int(x) if float(x).is_integer() else x for x in k)] += n
    return out


def character(p, q, t):
    """Weights (l1, l2, 2T) of the irreducible representation, from Gelfand-Tsetlin patterns."""
    out = Counter()
    m = (p + q, q, 0)
    for a in range(m[1], m[0] + 1):
        for b in range(m[2], m[1] + 1):
            for c in range(b, a + 1):
                w = (c, a + b - c, sum(m) - a - b)
                for j in range(-t, t + 1, 2):
                    out[w[0] - w[1], w[1] - w[2], j] += 1
    return out


def net(cont):
    out = Counter()
    for (p, q, t, y), n in cont.items():
        k, kb = (p, q, t, y), (q, p, t, -y)
        if k == kb:
            continue
        a, s = (k, 1) if (k in FAM or (kb not in FAM and k > kb)) else (kb, -1)
        out[a] += s * n
    return {k: n for k, n in out.items() if n}


def factors(sp):
    """Simple factors of the gauge group from the charged vectors: [roots, rank, level]."""
    r = [q for q in sp.gauge if any(q)]
    assert all(sp.gauge[q] == 1 for q in r)
    x = np.array(r, float).reshape(-1, 22) / U
    ip = sp.lat.ip(x, x)
    left, out = set(range(len(r))), []
    while left:
        grp = [left.pop()]
        for i in grp:
            near = {j for j in left if abs(ip[i, j]) > 1e-6}
            left -= near
            grp += near
        nn = np.diag(ip)[grp]
        rk = int(np.linalg.matrix_rank(x[grp], tol=1e-6))
        out.append((len(grp), rk, round(float(2 / nn.max()), 4), int((nn < nn.max() - 1e-6).sum())))
    return sorted(out), x


def anomalies(sp, fr):
    """Exact Green-Schwarz test: sum of (x.q)(y.q)(z.q) = k sym(t.x (y.z)), t = sum q, on a basis of I."""
    lat = sp.lat
    b = np.round(6 * lat.I).astype(int).astype(object)  # integers over 6 (glue 1/3, delta 1/2)
    q = np.array(list(sp.chiral), dtype=object)
    n = np.array(list(sp.chiral.values()), dtype=object)
    x = q @ sp.gram @ b.T  # units 1/(6 U)
    g = b @ sp.gram @ b.T  # units 1/36
    t = n @ x
    r = len(b)
    ratio, ok = set(), True
    for i in range(r):
        xi = x[:, i] * n
        cub = (x * xi[:, None]).T @ x
        for j in range(i, r):
            for k in range(j, r):
                rhs = t[i] * g[j, k] + t[j] * g[i, k] + t[k] * g[i, j]
                if rhs == 0:
                    ok &= cub[j, k] == 0
                else:
                    ratio.add(Fr(int(cub[j, k]), int(rhs)) / U**2)
    y = fr[3] - (4 * fr[0] + 2 * fr[1]) / 3 - fr[2]
    tv = np.linalg.solve(g.astype(float) / 36, (t / (6 * U)).astype(float)) @ lat.I
    return {
        "Green-Schwarz": ok and len(ratio) <= 1,
        "ratio (3 x cubic / Tr q |x|^2)": [str(3 * z) for z in ratio],
        "|t|^2": round(float(lat.ip(tv, tv)), 6),
        "Tr Y": round(float(lat.ip(tv, y)), 6),
        "Tr Y^3": round(float((n * sp.dots(y) ** 3).sum()), 6),
        "t.roots": round(float(np.abs(lat.ip(factors(sp)[1], tv)).max(initial=0)), 9),
    }, tv


def report(sp, fr, tach=True):
    lat, m = sp.lat, sp.m
    fac, roots = factors(sp)
    a, b, w, f = fr
    y = f - (4 * a + 2 * b) / 3 - w
    ra, rb, rw = (lat.ip(roots, v) for v in (a, b, w))
    inside = 4 / 3 * (ra**2 + ra * rb + rb**2) + rw**2 + lat.ip(roots, y) ** 2 / lat.ip(y, y)
    nr = np.einsum("ni,ij,nj->n", roots, lat.gram, roots)
    touch = (np.abs(ra) + np.abs(rb) + np.abs(rw) + np.abs(lat.ip(roots, y))) > 1e-6
    cont = content(sp, fr)
    anom, _ = anomalies(sp, fr)
    singlet = [k for k in cont if (k[0] - k[1]) % 3 == 0]
    qem = [(k[2] / 2 + k[3] / 6) % 1 for k in singlet]
    frac3 = [((k[0] - k[1]) * 2 / 3 + k[2] / 2 + k[3] / 6) % 1 for k in cont]
    z = (0,) * 22
    vec = Counter()
    for (r0, q, g), n in sp.vectors.items():
        if r0 == 6:
            vec[f"{'neutral' if q == z else 'charged'} {g}"] += n
    out = {
        "N": str(sp.susy),
        "vectors by sector": dict(vec),
        "rank": sp.gauge[z],
        "rank of I": lat.r,
        "factors (roots, rank, level, short)": fac,
        "roots in the span of the Standard Model": int((np.abs(inside - nr) < 1e-6).sum()),
        "roots with some Standard Model charge": int(touch.sum()),
        "levels": [
            round(float(v), 6) for v in (2 / lat.ip(a, a), 2 / lat.ip(w, w), 2 * lat.ip(y, y))
        ],
        "net": {FAM.get(k, str(k)): n for k, n in net(cont).items()},
        "content": {str(k): n for k, n in sorted(cont.items(), key=str)},
        "electric charges integral": not any(min(v, 1 - v) > 1e-6 for v in qem + frac3),
        "anomalies": anom,
    }
    if tach:
        t = m.tachyons()
        out["negative right energies"] = len(t)
        out["tachyons"] = sum(x[2] for x in t)
    return out


def lattice_argument(lat, chi, h, s, f):
    """F in I and F.h, F.s, F.chi integral: every state of every mass has F.P integral."""
    c = f @ np.linalg.pinv(lat.I)
    return {
        "F in I": bool(np.abs(c - np.round(c)).max() < 1e-6 and np.abs(c @ lat.I - f).max() < 1e-6),
        "F.h, F.s, F.chi": [round(float(lat.ip(f, v)), 6) for v in (h, s, chi)],
    }


def family_vectors(row, author):
    h, s = key_of(row, "432 h"), key_of(row, "432 s")
    fr = [np.array(x, float) / 432 for x in row["432 frame a, b, w, F"]]
    del author
    return h, s, fr


def models(path, row, orders=(0, 1), torsions=(0, 1, 2), lifts=(0, 1, 2)):
    m, lat, _ = load(path, row)
    h, s, fr = family_vectors(m, None)
    R = glue_vectors(lat)
    for o in orders:
        r = R if o == 0 else R[[1, 0, 2]]
        for lf in lifts:
            for t in torsions:
                yield (o, t, lf), m, Model(lat, a2cubed_right(), r, h + lf * R[2], s, t), fr


def main(path, rows, *more):
    for row in map(int, rows.split(",")):
        for tag, m, mod, fr in models(path, row):
            t0 = time.time()
            sp = Spectrum(mod)
            c = content(sp, fr)
            nt = {FAM.get(k, str(k)): n for k, n in net(c).items()}
            print(
                row,
                "case",
                m["case"],
                "(order, torsion, lift)",
                tag,
                mod.info["torsions"],
                "N",
                sp.susy,
                "d",
                mod.d,
                "vectors",
                sum(sp.gauge.values()),
                "chiral",
                sum(sp.chiral.values()),
                "net",
                nt,
                f"{time.time() - t0:.1f} s {memory():.0f} MB",
                flush=True,
            )
            if "full" in more and nt == dict.fromkeys(nt, nt.get("Q")) and len(nt) == 5:
                print(json.dumps(report(sp, fr), indent=1))
                print(lattice_argument(mod.lat, mod.chi, mod.W[0][:22], mod.W[1][:22], fr[3]))
    assert len(G18) == 18


if __name__ == "__main__":
    main(*sys.argv[1:])
