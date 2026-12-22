"""Models without supersymmetry chosen by their electric charges: first F, then the shift delta.

Q_em + triality/3 = p.F is an integer in every sector and at every mass iff F is in I and F.h_theta,
F.delta are integers (R6052). F is the sum of the projection on colour (norm 4/3 at level 2), of the
weak root r (norm 1) and of Y (norm k_Y/2), so k_Y = 10/3 means F^2 = 4.

`vectors`   the F of I with F^2 = 4 and F.h_theta integer.
`rules`     the triples (F, colour factor, weak root) that a given d allows.
`compute`   exact massless states and tachyons of (d, s) with the Hamiltonian enumeration of
            verify_610_hamiltonian.py; s = +-1 is the discrete torsion.
`content`   {(l1, l2, lw, 6Y): number of left-handed multiplets} for one rule.
`scan`      one representative per class of the complete list of shifts under the Weyl group of the
            gauge group (e6_no_susy.complete, weyl_classes). Every consistent shift is covered.
            With --sample N only N random classes, plus those of the shifts in the array
            FILE.npy given with --extra.
`edge`      scalars that a torus modulus makes tachyonic; `safe_dimension` counts the moduli left.

Run: python .../e6_charge_rule.py ORB.pkl OUT.pkl [--count | --sample N [--extra FILE]]
(ORB = pickle with orb, gi, factors, as in e6_no_susy_orbits.setup).
"""

import itertools
import pickle
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import e6_no_susy as ns
import e6_no_susy_orbits as eo
import numpy as np
import verify_610_hamiltonian as vh

FAMILY = {(1, 0, 1, 1): 1, (0, 1, 0, -4): 1, (0, 1, 0, 2): 1, (0, 0, 1, -3): 1, (0, 0, 0, 6): 1}


class Start:
    """The supersymmetric model: lattice, roots, F vectors, Weyl classes of the shifts."""

    def __init__(self, path):
        raw = pickle.loads(Path(path).read_bytes())
        self.orb, self.gi = raw["orb"], np.array(raw["gi"].tolist(), float)
        self.simple = [[np.round([float(x) for x in s]) for s in (f[0] if "factors" in raw else f)]
                       for f in raw.get("factors", raw.get("simple"))]
        self.g = np.linalg.inv(self.gi)
        self.h = np.array([float(x) for x in self.orb.I.coords(self.orb.h)])
        self.roots = [eo.root_system(f, self.gi) for f in self.simple]
        self.d, self.rep = ns.complete(self.orb)
        self.label = ns.weyl_classes(self.d, [s for f in self.simple for s in f], self.gi)
        self.f = self.vectors()
        self.model = None

    def vectors(self, norm=4):
        u = np.array(vh._lll(self.g).tolist(), float)
        x = vh.short(u @ self.g @ u.T, np.zeros(len(u)), norm) @ u
        x = np.round(x[np.abs(np.einsum("ni,ij,nj->n", x, self.g, x) - norm) < 1e-6])
        y = x @ self.g @ self.h
        return x[np.abs(y - np.round(y)) < 1e-6]

    def colour_part(self, f, c):
        """Projection of F on the factor c, as a vector in the basis of I."""
        r = np.array(self.simple[c])
        return (r @ f) @ np.linalg.inv(r @ self.gi @ r.T) @ r @ self.gi

    def rules(self, d=None):
        out = []
        for f in self.f:
            if d is not None and round(float(f @ self.g @ d)) % 2:
                continue
            for c, s in enumerate(self.simple):
                if len(s) != 2 or abs(s[0] @ self.gi @ s[0] - 1) > 1e-6:
                    continue
                p = self.colour_part(f, c)
                if abs(p @ self.g @ p - 4 / 3) > 1e-6:
                    continue
                if d is not None and any(not eo.even(r, d) for r in s):
                    continue
                for w, t in enumerate(self.roots):
                    for r in t if w != c else ():
                        if abs(r @ self.gi @ r - 1) < 1e-6 and abs(r @ f - 1) < 1e-6 \
                                and (d is None or eo.even(r, d)):
                            out.append((f, c, w, r))
        return out

    def compute(self, rep, s):
        """(fermions, scalars, tachyons): counters of 6 x charges, left-handed fermions."""
        if self.model is None:
            self.model = vh.Model(self.orb, rep, s)
        m = self.model
        m.s, m.delta, m.seen = s, np.array(rep, float) / 2 @ m.ib, Counter()
        tach = 0
        for a, al in ((0, 1), (2, 1), (1, 1), (3, 1), (0, 0), (1, 0), (2, 0), (3, 0)):
            n = sum(m.states(a, al, below=True).values())
            tach += n * (2 if a in (1, 2) else 1)
        ferm, scal = Counter(), Counter()
        if tach:
            return ferm, scal, tach
        for a, al in itertools.product(range(4), (0, 1)):
            for (q, r), n in m.states(a, al).items():
                r0 = -r[0]
                if r0 == 0:
                    scal[tuple(map(int, q))] += n
                    if a in (1, 2):
                        scal[tuple(-int(x) for x in q)] += n
                elif abs(r0) == 3 and (a in (1, 2) or r0 > 0):
                    ferm[tuple(int(x) * (1 if r0 > 0 else -1) for x in q)] += n
        return ferm, scal, 0

    def content(self, states, rule):
        """Multiplets of colour x weak with 6Y, and Tr Y; asserts that the charges are standard."""
        f, c, _, r = rule
        p = self.colour_part(f, c)
        t3 = self.gi @ r                                             # T3 = q.t3 for r^2 = 1
        y = f - p - t3
        q = np.array(list(states), float) / 6
        n = np.array(list(states.values()))
        s = next((a, b) for a in self.roots[c] for b in self.roots[c]
                 if abs(a @ self.gi @ b + .5) < 1e-6 and abs(a @ f) < 1e-6 and b @ f > 0)
        lab = np.array([2 * q @ self.gi @ s[0], 2 * q @ self.gi @ s[1], 2 * q @ t3, 6 * q @ y]).T
        assert np.abs(lab - np.round(lab)).max() < 1e-5
        lab = np.round(lab).astype(int)
        assert ((lab[:, 3] + 3 * lab[:, 2] + 2 * (lab[:, 0] - lab[:, 1])) % 6 == 0).all()
        w = defaultdict(Counter)
        for (l1, l2, lw, k), m in zip(lab.tolist(), n, strict=True):
            w[k][l1, l2, lw] += int(m)
        out = {}
        for k, x in w.items():
            for l1, l2, lw in list(x):
                if min(l1, l2, lw) >= 0:
                    m = sum(e * (x[l1 + i, l2 + j, lw] - x[l1 + i, l2 + j, lw + 2])
                            for (i, j), e in ns.RHO)
                    if m:
                        out[l1, l2, lw, k] = m
        return dict(sorted(out.items())), int(n @ lab[:, 3])

    def edge(self, rep, s=1, sectors=(0, 2)):
        """Tensors p_L x p_R of the scalars that a torus modulus makes tachyonic at first order.

        The moduli mix the 8 left directions with theta = -1 with the right plane 3. A scalar with
        r = 0 (sector h) or its analogue in theta^2 h has mass^2 = p_R^2 - const, and a boost eps
        changes p_R^2 by 2 p_L.eps.p_R plus a positive second order term."""
        if self.model is None:
            self.model = vh.Model(self.orb, rep, s)
        m = self.model
        m.s, m.delta = s, np.array(rep, float) / 2 @ m.ib
        minus = sum((-1) ** k * np.linalg.matrix_power(m.act, k) for k in range(6)) / 6
        out = []
        for a in sectors:
            rs = m.right(a, 1, -1e-4)
            if not rs:
                continue
            p, l2, r2 = m.momenta(a, 1, -2 * m.el[a], -2 * min(x for _, x in rs))
            sign = p @ m.g @ m.delta - (m.ip(m.delta, m.delta) - 1) / 2
            for r, er in rs:
                nl = -l2 / 2 - m.el[a]
                ok = (np.abs(er + r2 / 2) < 1e-6) & (r2 > 1e-6)
                ok &= (np.abs(nl) < 1e-6) | (np.abs(nl - 1) < 1e-6)
                ok &= np.cos(2 * np.pi * (sign - r @ vh.W)) > .5
                out.append(p[ok] @ minus)
        p = np.concatenate(out) if out else np.zeros((0, 28))
        fl, fr = frame(m.gl, minus), frame(m.gr, minus)
        assert (fl.shape[1], fr.shape[1]) == (8, 2)
        t = np.einsum("ni,nj->nij", p @ fl, p @ fr).reshape(-1, 16)
        return np.unique(np.round(t, 6) + 0., axis=0) if len(t) else t


def safe_space(t):
    """Orthonormal rows spanning the eps with t_i.eps = 0 for all i (8 x 2 matrices, flattened)."""
    if not len(t):
        return np.eye(16)
    _, x, v = np.linalg.svd(t)
    return v[(x > 1e-5).sum():]


def boosted(model, eps):
    """(gram_l, gram_r) after a finite move eps (8 x 2) of the torus moduli of plane 3."""
    from scipy.linalg import expm
    minus = sum((-1) ** k * np.linalg.matrix_power(model.act, k) for k in range(6)) / 6
    c = np.hstack([frame(model.gl, minus), frame(model.gr, minus)])
    rows = np.linalg.svd(minus)[2][:10]
    x = np.zeros((10, 10))
    x[:8, 8:], x[8:, :8] = eps, eps.T
    b = np.eye(28) + c @ (expm(x) - np.eye(10)) @ np.linalg.solve(rows @ c, rows)
    assert np.abs(b @ model.g @ b.T - model.g).max() < 1e-8
    assert np.abs(b @ model.act - model.act @ b).max() < 1e-8
    return b @ model.gl @ b.T, b @ model.gr @ b.T


def frame(form, minus):
    """Orthonormal coordinates of the theta = -1 eigenspace of the left or of the right movers."""
    val, vec = np.linalg.eigh(minus @ form @ minus.T)
    keep = val > 1e-6
    return form @ minus.T @ vec[:, keep] / np.sqrt(val[keep])


def safe_dimension(t):
    """Dimension of the cone {eps : t_i.eps >= 0 for all i} in the 16 torus moduli."""
    from scipy.optimize import linprog
    t = t[np.abs(t).max(1) > 1e-5] if len(t) else t
    if not len(t):
        return 16
    n = len(t)                               # maximise the number of strict inequalities
    res = linprog(np.r_[np.zeros(16), -np.ones(n)], A_ub=np.hstack([-t, np.eye(n)]),
                  b_ub=np.zeros(n), bounds=[(None, None)] * 16 + [(0, 1)] * n, method="highs")
    flat = t[res.x[16:] < .5]
    return 16 - (np.linalg.matrix_rank(flat, 1e-5) if len(flat) else 0)


def net(spec):
    """Net chiral content: positive entries only."""
    out = {k: m - spec.get((k[1], k[0], k[2], -k[3]), 0) for k, m in spec.items()}
    return {k: m for k, m in sorted(out.items()) if m > 0}


def families(spec):
    """Number n > 0 if the net content is n families (either orientation), else 0."""
    x = net(spec)
    for sign in (1, -1):
        fam = {k if sign > 0 else (k[1], k[0], k[2], -k[3]) for k in FAMILY}
        if set(x) == fam and len(set(x.values())) == 1:
            return next(iter(x.values()))
    return 0


def scan(path, out, count=False, sample=None, extra=None):
    st = Start(path)
    free = st.rules()
    kept = (st.d == st.rep).all(1)
    first = {}
    for i, c in enumerate(st.label):
        first.setdefault(int(c), i)
    old = set(st.label[kept].tolist())
    jobs = {c: (i, st.rules(st.d[i])) for c, i in first.items()}
    good = {c: v for c, v in jobs.items() if v[1]}
    print("vectors F", len(st.f), "rules before the shift", len(free), "classes", len(first),
          "with a rule", len(good), "of them not in the old list", len(set(good) - old), flush=True)
    if count:
        return
    if sample is not None:
        pick = np.random.default_rng(0).permutation(sorted(good))[:sample].tolist()
        if extra:
            weight = 1 << np.arange(st.d.shape[1])
            pick += st.label[np.isin(st.d @ weight, np.load(extra) @ weight)].tolist()
        good = {c: good[c] for c in sorted(set(pick) & set(good))}
        print("sample", len(good), flush=True)
    res = {}
    for c, (i, rules) in sorted(good.items()):
        for s in (1, -1):
            t = time.time()
            ferm, scal, tach = st.compute(st.rep[i], s)
            line = {"d": st.d[i].tolist(), "rep": st.rep[i].tolist(), "new": c not in old,
                    "tachyons": tach, "fermions": ferm, "scalars": scal, "found": []}
            if ferm:
                q = np.array(list(ferm), float) / 6
                bad = eo.anomaly(q, np.array(list(ferm.values())), st.gi)[1]
                assert bad < 1e-6, (c, s, bad)
                for rule in rules:
                    spec, tr = st.content(ferm, rule)
                    if tr == 0:
                        line["found"].append((rule, spec))
            res[c, s] = line
            nets = Counter(families(x) for _, x in line["found"])
            print(c, s, "new" if c not in old else "old", "tachyons", tach, "fermions",
                  sum(ferm.values()), "rules", len(rules), "families", dict(nets),
                  f"{time.time() - t:.1f} s", flush=True)
            Path(out).write_bytes(pickle.dumps(res))


if __name__ == "__main__":
    scan(sys.argv[1], sys.argv[2], "--count" in sys.argv,
         int(sys.argv[sys.argv.index("--sample") + 1]) if "--sample" in sys.argv else None,
         sys.argv[sys.argv.index("--extra") + 1] if "--extra" in sys.argv else None)

