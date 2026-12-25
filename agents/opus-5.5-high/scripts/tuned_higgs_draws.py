# ruff: noqa: E501
r"""Task tuned-higgs: random draws of one set with ONE tuned doublet. Own code; terms from tuned_higgs_terms.py, forces with Tower of b8_forces.py (two loops).

A draw: every term gets a coefficient of modulus 1/3 to 3 (uniform logarithm) and a free phase; cubic Q u H_u has 2^(1/3)/2^(1/2) in units of g_st; |v|^2 is a D-flat point
(the stored one, or a random one of the same support). Units of masses: 1/sqrt(alpha') = 1.22e18 g_st GeV.
Tuning: one allowed entry of the H_u - H_d block is changed so that its determinant is zero; accepted if its modulus changes by a factor between 1/3 and 3.
Run: python FILE TERMS.npz DRAWS OUT.json [K cut of all terms = 99] [DELTA colour,weak,Y, or ""] [fixed: the stored |v|^2, for a solved vacuum]
"""

import itertools
import json
import sys
from collections import Counter
from math import log, pi, sqrt

import numpy as np
from a2cubed_37_model import memory
from b8_forces import FLOOR, LU, XMIN, Tower
from scipy.optimize import linprog

B8 = (-7.79885533, -7.59485167, -7.98616648)
MS = [1e9, 10**9.75, 10**10.5]
PAIRS = {"d": "db d", "Q": "Qb Q", "u": "ub u", "e": "eb e", "T": "W3 W3", "6": "sixb six"}
# charge of H_u, H_d, the partners of leptons, leptons, N and its partner under the kept symmetry
SECTOR = {"B+L-2Y": (2, 1, 1, 2, 2, 1), "baryon triality": (1, 2, 1, 2, 0, 0), "matter parity": (0, 0, 1, 1, 1, 1)}
XS = np.linspace(XMIN, 16, 14)


def null(a, n):
    """n null vectors (columns) of a, rows scaled first; also the smallest kept singular value over the largest dropped one."""
    if not a.shape[0]:
        return np.eye(a.shape[1], n, dtype=complex), np.inf
    s = np.linalg.norm(a, axis=1)
    a = a / np.where(s > 0, s, 1)[:, None]
    _, v, w = np.linalg.svd(a)
    k = a.shape[1] - n
    return w[k:].conj().T, (v[k - 1] if k and k <= len(v) else 0.0 if k else np.inf)


class Set:
    eaten = 0

    def __init__(self, path, cut=99):
        z = self.z = np.load(path)
        self.chi, self.v2 = z["chi"], z["v2"]
        self.eaten = int(z["eaten"]) if "eaten" in z.files else 0
        self.n = len(self.v2)
        self.ops = [k[:-2] for k in z.files if k.endswith(" t") and " " in k[:-2]]
        self.t = {}
        for o in self.ops:
            t = z[o + " t"].astype(int)
            k = (t < self.n).sum(1)
            ok = k <= cut
            self.t[o] = t[ok], z[o + " e"][ok].astype(int), k[ok], tuple(z[o + " rows"])
        c = lambda o, a: self.chi[z[f"{o} {a}"]]  # noqa: E731
        self.kind = str(z["kind"])
        a, b, *_ = SECTOR[self.kind]
        self.hu, self.hd = np.flatnonzero(c("H L", 0) == a), np.flatnonzero(c("H L", 1) == b)

    def block(self):
        """Determinant of the H_u - H_d block: {order: number of different monomials in the vevs}, and orders of the entries."""
        t, e, k, _ = self.t["H L"]
        ent = {}
        for x, y, n in zip(t, e, k, strict=True):
            if y[0] in self.hu and y[1] in self.hd:
                ent.setdefault((int(np.flatnonzero(self.hu == y[0])[0]), int(np.flatnonzero(self.hd == y[1])[0])), []).append(tuple(x[:n].tolist()))
        mono = set()
        if len(self.hu) == len(self.hd):
            for p in itertools.permutations(range(len(self.hu))):
                if all((i, j) in ent for i, j in enumerate(p)):
                    acc = {()}
                    for i, j in enumerate(p):
                        acc = {tuple(sorted(a + b)) for a in acc for b in ent[i, j]}
                        if len(acc) > 200000:
                            break
                    mono |= acc
        least = [[min((len(b) for b in ent.get((i, j), [])), default=None) for j in range(len(self.hd))] for i in range(len(self.hu))]
        return dict(sorted(Counter(map(len, mono)).items())), least

    def points(self, number, rng):
        """D-flat |v|^2: (1 - z) A + z B of the same support, z uniform in 0..1: A mixes points that minimise random positive costs (small vevs), B points of
        random costs of both signs (large vevs); 0.2 <= |v|^2 48 pi^2 <= 150, that is 0.02 <= |v| <= 0.56.
        The stored point is not used: the published ones have some |v|^2 rounded to zero."""
        q, tr = self.z["q"], self.z["tr"]
        out = []
        u, s, vt = np.linalg.svd(q.T, full_matrices=False)
        r = (s > 1e-9 * s[0]).sum()
        a, b = np.diag(s[:r]) @ vt[:r], -(u[:, :r].T @ tr)
        vert = [], []
        for i in range(32):
            z = linprog(rng.exponential(size=self.n) if i % 2 else rng.normal(size=self.n), A_eq=a, b_eq=b, bounds=(0.2, 150), method="highs")
            if not z.status:
                vert[i % 2].append(z.x)
        assert vert[0], "no D-flat point with every |v| above 0.02"
        while len(out) < number:
            w = rng.random()
            out.append(sum(k * rng.dirichlet(np.full(len(v), 0.4)) @ np.array(v) for k, v in ((w, vert[0]), (1 - w, vert[1]))))
        return out

    def tensor(self, o, v, rng):
        t, e, k, shape = self.t[o]
        c = np.exp(rng.uniform(-log(3), log(3), len(t)) + 2j * pi * rng.random(len(t)))
        if o == "Q u H":
            c = np.where(k == 0, 2 ** (1 / 3) / sqrt(2) * c / np.abs(c), c)
        x = np.zeros(shape, complex)
        np.add.at(x, tuple(e.T), c * np.r_[v, 1.0][t].prod(1))
        return x


def tune(h, rng):
    """h with one entry changed so that det = 0: (matrix, factor, number of acceptable entries, entry). Entries whose change is the smallest are not preferred."""
    n = len(h)
    s = np.linalg.norm(h, axis=1)
    if not (s > 0).all():
        return None
    g = h / s[:, None]
    d, ok = np.linalg.det(g), []
    for i, j in np.argwhere(h != 0):
        m = np.delete(np.delete(g, i, 0), j, 1)
        c = (-1) ** (i + j) * (np.linalg.det(m) if n > 1 else 1.0)
        if abs(c) < 1e-14:
            continue
        f = 1 - d / c / g[i, j]
        if 1 / 3 <= abs(f) <= 3:
            ok.append((i, j, f))
    if not ok:
        return None
    i, j, f = ok[rng.integers(len(ok))]
    h = h.copy()
    h[i, j] *= f
    return h, complex(f), len(ok), (int(i), int(j))


def forces(masses, delta, tower={}):  # noqa: B006
    """Least miss in 1/alpha (two loops) for each m_S of MS with 0 and with 1 chosen copy; x free. masses: {type: [in units of 1/sqrt(alpha')]}."""
    gr = tuple((t, 1) for t in sorted(masses) for _ in masses[t])
    if (gr, delta) not in tower:
        tower[gr, delta] = Tower(list(gr), delta, 1), Tower(list(gr), delta, 2)
    one, two = tower[gr, delta]
    lm = np.log([m for t in sorted(masses) for m in masses[t]])
    fl = np.log([FLOOR.get(t, 1e3) for t, _ in gr])
    out = []
    for ms in MS:
        end = one.end(XS)
        nat = np.minimum(end[:, None] + LU + lm, end[:, None])
        nat = np.maximum(nat, 0)
        lg = np.full(len(XS), log(ms))
        f2 = two.at(XS, lg, nat)
        sh = f2 - one.at(XS, lg, nat)
        fine = np.linspace(XMIN, 16, 120)
        e2 = one.end(fine)
        n2 = np.minimum(e2[:, None] + LU + lm, e2[:, None])
        s2 = np.array([np.interp(fine, XS, sh[:, i]) for i in range(3)]).T
        b0 = np.abs(one.at(fine, np.full(120, log(ms)), n2) + s2).max(1)
        best = [float(b0.min()), None, None]
        # one chosen copy
        u = np.linspace(0, 1, 40)
        for c in range(len(gr)):
            if c and gr[c] == gr[c - 1] and abs(lm[c] - lm[c - 1]) < 1e-12:
                continue
            x, w = np.repeat(fine[::3], 40), np.tile(u, 40)
            e = np.repeat(e2[::3], 40)
            n = np.repeat(n2[::3], 40, 0)
            n[:, c] = fl[c] + w * (e - fl[c])
            r = np.abs(one.at(x, np.full(len(x), log(ms)), n) + np.repeat(s2[::3], 40, 0)).max(1)
            i = int(r.argmin())
            if best[1] is None or r[i] < best[1]:
                z = np.abs(two.at(x[i : i + 1], np.array([log(ms)]), n[i : i + 1])).max()
                best[1], best[2] = float(min(r[i], z) if abs(r[i] - z) < 0.3 else z), [gr[c][0], float(f"{np.exp(n[i, c]):.2g}"), round(float(x[i]), 2)]
        out.append(best)
    return out


def draw(s, v2, rng, delta, with_forces=True):
    v = np.sqrt(v2 / 48) / pi
    r = {"eps": float(np.exp(np.log(np.maximum(v, 1e-9)).mean()))}
    x = {o: s.tensor(o, v, rng) for o in s.ops}
    # masses of the pairs
    mass, light, gap = {}, {}, []
    for t, o in PAIRS.items():
        if o not in x:
            if t not in "T6":
                light[t] = np.eye(3, dtype=complex)
            continue
        a = x[o]
        if t in "T6":
            mass[t] = np.linalg.svd(a + a.T if t == "T" else a, compute_uv=False)
            continue
        mass[t] = np.linalg.svd(a, compute_uv=False)
        light[t], g = null(a, a.shape[1] - a.shape[0])
        gap.append(g)
    hl = x["H L"]
    h = hl[np.ix_(s.hu, s.hd)]
    z = tune(h, rng)
    r["tunable"] = z is not None
    if z is None:
        return r
    h, f, r["entries"], _ = z
    r["factor"] = abs(f)
    r["natural mu (GeV)"] = float(np.linalg.svd(hl[np.ix_(s.hu, s.hd)], compute_uv=False)[-1] * 1.22e18 * 1.12)
    hd, _ = null(h, 1)
    hu, _ = null(h.T, 1)
    hu, hd = hu[:, 0], hd[:, 0]
    c1 = s.chi[s.z["H L 0"]]
    c2 = s.chi[s.z["H L 1"]]
    rest = [np.linalg.svd(h, compute_uv=False)[:-1]]
    _, _, cb, cl, cn, cm = SECTOR[s.kind]
    ll, hbar = np.flatnonzero(c2 == cl), np.flatnonzero(c1 == cb)
    lep, _ = null(hl[np.ix_(hbar, ll)], 3)
    if len(hbar):
        rest.append(np.linalg.svd(hl[np.ix_(hbar, ll)], compute_uv=False))
    i0, j0 = np.flatnonzero(c1 == 0), np.flatnonzero(c2 == 0)
    if len(i0) and s.kind != "matter parity":
        rest.append(np.linalg.svd(hl[np.ix_(i0, j0)], compute_uv=False))
    mass["L"] = np.concatenate(rest)
    if s.eaten:  # pairs eaten by the vectors of a broken hidden root with hypercharge: they weigh about M_s and are left out
        mass["e"] = np.sort(mass["e"])[s.eaten :]
    r["masses (GeV)"] = {t: sorted(float(f"{m * 1.22e18 * 1.12:.3g}") for m in ms) for t, ms in mass.items()}
    r["all massive"] = bool(all(min(ms) * 1.22e18 * 1.12 > FLOOR.get(t, 1e3) for t, ms in mass.items() if len(ms)))
    # Yukawas (units of g_st = 1.12)
    g = 1.12
    y = x["Q u H"][:, :, s.hu] @ hu
    cub = np.zeros(len(s.hu))
    cub[[list(s.hu).index(k) for k in {e[2] for e, k in zip(s.t["Q u H"][1], s.t["Q u H"][2], strict=True) if k == 0} if k in s.hu]] = 1
    r["weight of cubic H_u"] = float((cub * abs(hu) ** 2).sum())
    up = g * np.linalg.svd(light["Q"].T @ y @ light["u"], compute_uv=False)
    dn = g * np.linalg.svd(light["Q"].T @ (x["Q d L"][:, :, s.hd] @ hd) @ light["d"], compute_uv=False)
    a = x["L L e"]
    a = a - a.transpose(1, 0, 2)
    le = g * np.linalg.svd(lep.T @ np.einsum("ijk,j->ik", a[np.ix_(ll, s.hd)], hd) @ light["e"], compute_uv=False)
    r |= {"up": up.tolist(), "down": dn.tolist(), "lepton": le.tolist()}
    # Dirac neutrinos: singlets of charge 2 and 1 with the charged hidden gauginos
    n1, n2 = np.flatnonzero(s.chi[s.z["N N 0"]] == cm), np.flatnonzero(s.chi[s.z["N N 0"]] == cn)
    nn = x["N N"] + x["N N"].T
    ga = s.z["gaugino"]
    big = np.zeros((ga[:, 0].max() + 1 if len(ga) else 0, len(nn)), complex)
    for i, j, k in ga:
        big[i, j] += sqrt(2) * v[k]
    big2 = big[:, n2]
    top = nn[np.ix_(n1, n2)]
    m = np.vstack([top, big2[np.abs(big2).sum(1) > 0]])
    r["net N"] = len(n2) - len(n1)
    if s.kind == "matter parity":  # seesaw with every odd singlet; masses in eV with v_u = 123 GeV
        c = g * np.einsum("ijk,ia,j->ak", x["L H N"][np.ix_(ll, s.hu)], lep, hu)[:, n2]
        w, d, wt = np.linalg.svd(top)
        ok = d > 1e-13
        ce = c @ wt[ok].conj().T
        r["singlets N without mass"] = int((~ok).sum())
        r["seesaw (eV)"] = (np.linalg.svd(ce @ np.diag(1 / d[ok]) @ (w[:, ok].conj().T @ c.T), compute_uv=False) * 123**2 / 1.22e18 / 1.12 * 1e9).tolist()
    elif len(n2) - len(m) > 0 or r["net N"] > 0:
        n, gp = null(m, max(3, len(n2) - np.linalg.matrix_rank(m, tol=1e-13)))
        r["light N"] = n.shape[1]
        c = np.einsum("ijk,ia,j->ak", x["L H N"][np.ix_(ll, s.hu)], lep, hu)
        yn = g * np.linalg.svd(c[:, n2] @ n, compute_uv=False)
        r["neutrino Yukawa"], r["neutrino gap"] = yn.tolist(), float(gp)
    if with_forces:
        r["forces"] = forces({t: list(np.maximum(ms, 1e-18)) for t, ms in mass.items() if len(ms)}, delta)
    return r


def judge(r):
    p = {"5 masses": r["all massive"], "6 top": r["up"][0] >= 0.4, "7a up": r["up"][1] / r["up"][0] <= 0.03 and 0 < r["up"][2] / r["up"][0] <= 1e-3 and r["up"][2] > 1e-9,
         "7b bottom": 1e-3 <= r["down"][0] / r["up"][0] <= 0.1, "7c tau/bottom": 0.1 <= r["lepton"][0] / r["down"][0] <= 10, "7d rank 3": min(r["down"][2], r["lepton"][2], r["up"][2]) > 1e-9}
    if "forces" in r:
        p["8 forces, 4 chosen"] = min(f[1] for f in r["forces"]) <= 0.5
    y = r.get("neutrino Yukawa", [0])
    p["9 neutrinos"] = 0.03 <= r["seesaw (eV)"][0] <= 0.5 if "seesaw (eV)" in r else 0.03e-9 <= y[0] * 123 <= 0.5e-9
    return p


def quart(v):
    return [float(f"{a:.3g}") for a in np.quantile(v, [0.05, 0.25, 0.5, 0.75, 0.95])]


def main(path, draws, out, cut=99, delta=None, fixed=""):
    s = Set(path, int(cut))
    delta = tuple(map(float, delta.split(","))) if delta else B8  # "" = B8CDD4279DA2
    rng = np.random.default_rng(7320)
    mono, least = s.block()
    print("==", path, s.kind, "| H_u - H_d block", len(s.hu), "x", len(s.hd), "least orders", least, "| determinant, monomials by order", mono, flush=True)
    pts = [s.v2] if fixed else s.points(int(draws), rng)
    ok, tries = [], 0
    while len(ok) < int(draws) and tries < 60 * int(draws):  # redraw until the tuning is possible; the share is reported
        r = draw(s, pts[tries % len(pts)], rng, delta)
        tries += 1
        if r["tunable"]:
            ok.append(r)
        elif tries >= 60 and not ok:
            break
    rs = ok
    res = {"block": least, "monomials of the determinant by order": mono, "draws": tries, "tunable": len(ok), "net N": ok[0].get("net N") if ok else None}
    if ok:
        js = [judge(r) for r in ok]
        res["pass"] = {k: round(sum(j[k] for j in js) / len(rs), 4) for k in js[0]}
        res["5 to 7 together"] = round(sum(all(v for k, v in j.items() if k[0] in "567") for j in js) / len(rs), 4)
        res["5 to 8 together"] = round(sum(all(v for k, v in j.items() if k[0] != "9") for j in js) / len(rs), 4)
        res["5 to 9 together"] = round(sum(all(j.values()) for j in js) / len(rs), 4)
        res["points passed (without 9), best"] = max(sum(v for k, v in j.items() if k[0] != "9") for j in js)
        q = {"eps": [r["eps"] for r in ok], "factor": [r["factor"] for r in ok], "acceptable entries": [r["entries"] for r in ok], "natural mu (GeV)": [r["natural mu (GeV)"] for r in ok], "weight of cubic H_u": [r["weight of cubic H_u"] for r in ok]}
        for k in ("up", "down", "lepton", "neutrino Yukawa", "seesaw (eV)"):
            for i in range(3):
                w = [r[k][i] for r in ok if len(r.get(k, [])) > i]
                if w:
                    q[f"{k} {i + 1}"] = w
        q["bottom / top"] = [r["down"][0] / r["up"][0] for r in ok]
        q["tau / bottom"] = [r["lepton"][0] / r["down"][0] for r in ok]
        for n in (0, 1):
            q[f"forces miss, {n} chosen copies, best m_S"] = [min(f[n] for f in r["forces"]) for r in ok]
        for t in ok[0]["masses (GeV)"]:
            q[f"lightest {t} (GeV)"] = [r["masses (GeV)"][t][0] for r in ok]
        res["quantiles 5, 25, 50, 75, 95 %"] = {k: quart(v) for k, v in q.items()}
        res["chosen copy"] = Counter(min(r["forces"], key=lambda f: f[1])[2][0] for r in ok)
    json.dump(res, open(out, "w", encoding="utf8", newline="\n"), indent=1)
    print("  ", json.dumps({k: v for k, v in res.items() if k not in ("block", "monomials of the determinant by order", "quantiles 5, 25, 50, 75, 95 %")}))
    for k, v in res.get("quantiles 5, 25, 50, 75, 95 %", {}).items():
        print("   ", k, v)
    print("  peak MB", memory(), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
