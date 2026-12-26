r"""Order-2 neighbours of full rank 18 (task rank12-order2): net index and a sample of diagonals.

When 2 h2 lies in I and h2 in I*, the new lattice has roots that theta sends to minus themselves; in
a chamber of them theta' is a left rotation of order 3 of a rootless R^4 times a shift, I' has rank
18 and det 27 or 3. Gauge factors have level 1 or 3, so level 2 is always a diagonal. Index:
    U    fixed roots: 2 (x.h = 1/6), 1 (2/3); triples: 2 (3 x.h = 1/2), 1 (0)
    T1   x in I* + h, x^2 = 14/9, 8/9, 2/9: D_1 (1, 2, 5)
    T2   x in I_2* + 2h, the same norms: (1, 2, 5) (D_2 - D_1 s) / 2, s = +-1 by 3 x.h
    T3   fixed x in I_3* + 3h, x^2 = 2: +1, -1, 0 by the phase of theta
Three constants (C2, C3, S3) are fitted to the exact engine on the first models; the rest are tests.
Run: python FILE fit N | python FILE sample ONE.jsonl OUT.jsonl N
"""

import itertools
import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import quotient_three_rank12 as q3
import rank12_diag as rd
import rank12_order2 as r2
from quotient_three_flux import ONE, kernel, norm
from verify_610_hamiltonian import short

EPS = 1e-6
TAB = ((14, 1), (8, 2), (2, 5))
CONST = [0, 3, 1]                                             # C2, C3, S3


class High(r2.Neighbour):
    def __init__(self, par, c, vectors=True):
        super().__init__(par, c)
        assert len(self.i) == 18 and self.full == 27 and not self.odd
        ev = np.angle(np.linalg.eigvals(self.a.astype(float))) * 6 / 2 / np.pi
        assert Counter(np.abs(np.round(ev)).astype(int).tolist()) == {0: 18, 1: 4, 2: 6}
        self.angles = [Fr(1, 3)] * 2
        if vectors:
            f = np.round(short(self.gi.astype(float), np.zeros(18), 4.0)).astype(np.int16)
            self.f4 = f[np.einsum("ni,ij,nj->n", f, self.gi, f, dtype=float) == 4]
        self.cosets = {d: self.dual(d) for d in (1, 2, 3)}
        self.d1 = round(np.sqrt(27 / self.det))
        f2 = kernel(self.a @ self.a - ONE)
        self.d2 = round(np.sqrt(243 / np.linalg.det((f2 @ self.g @ f2.T).astype(float))))
        self.d3 = r2.fixed3(self)

    def count(self, h6, const=None):
        c2, c3, s3 = const or CONST
        h, out = np.array(h6) / 6 @ self.i, {}

        def put(k, x, n):
            c = out.setdefault(k, Counter())
            for q, y in zip(np.round(72 * x @ self.g @ self.i.T).astype(int), n, strict=True):
                c[tuple(q.tolist())] += y
        x, hh = self.x, self.x @ self.g @ h
        fx = (x @ self.a == x).all(1)
        one, three = hh % 1, (3 * hh + EPS) % 1
        n = np.where(fx, 2. * (np.abs(one - 1 / 6) < 1e-5) + (np.abs(one - 2 / 3) < 1e-5),
                     (2 * (np.abs(three - .5) < 1e-5) + (three < 1e-5)) / 3)
        put(0, x[n > 0], n[n > 0])
        for k, d in ((1, self.d1), (2, self.d2)):
            x, n, fx = self.points(k, k * h, 14 / 9)
            assert fx.all()
            sg = np.round(np.sin(6 * np.pi * (x @ self.g @ h) - np.pi / 6 + c2 * np.pi / 3), 6)
            for v, m in TAB:
                s = np.abs(n - v / 9) < EPS
                w = np.full(s.sum(), m * d) if k == 1 else m * (d - self.d1 * sg[s]) / 2
                put(k, x[s], w)
        x, n, fx = self.points(3, 3 * h, 2.)
        x = x[fx & (np.abs(n - 2) < EPS)]
        f = 1.5 * norm(x - 3 * h, self.g) + x @ self.g @ h - 1.5 * norm(h[None], self.g)[0]
        f = (np.round(6 * f).astype(int) + c3) % 6
        s = s3 * (1 if self.d3 % 3 == 2 else -1)
        put(3, x, s * np.where(f == 3, .5, np.where(f == 5, -.5, 0)))
        return out


def shifts(lat, n, seed=1):
    """n random level-matched 6 h."""
    rng = np.random.default_rng(seed)
    while n:
        c = rng.integers(0, 6, len(lat.i))
        if c @ lat.gi @ c % 12 == 8:
            n -= 1
            yield c.tolist()


def cases():
    """The neighbours of rank 18, one per orbit of the order-2 shift."""
    for kind, dig in q3.TYPES.items():
        par = q3.Lattice(kind[0], dig)
        for n, c in enumerate(r2.shifts2(par)[0]):
            lat = r2.Neighbour(par, c)
            if len(lat.i) == 18:
                yield [*kind, n], c, par


def fit(size):
    left = set(itertools.product(range(6), range(6), (1, -1)))
    seen = set()
    for name, c, par in cases():
        t0, lat = time.time(), High(par, c)
        if (key := lat.key()) in seen:
            continue
        seen.add(key)
        for h6 in shifts(lat, size):
            orb = lat.orbifold(h6)
            spec = q3.fa.spectrum(orb)
            eng = {k: q3.net(v) for k, v in lat.engine(orb, spec).items()}

            def bad(const, lat=lat, h6=h6, eng=eng):
                cnt = {k: q3.net(v) for k, v in lat.count(h6, const).items()}
                return [float(sum(abs(eng[k][q] - cnt[k][q]) for q in {*eng[k], *cnt[k]}
                                  if any(q))) for k in range(4)]
            best = {x: bad(x) for x in left}
            keep = {x for x, v in best.items() if not any(v)}
            vec = sum(any(c) for c, _ in q3.fa.gauge_bosons(spec)[0])
            print(name, key, "D", lat.d1, lat.d2, lat.d3, "N", q3.fa.supersymmetries(orb, spec),
                  "tachyons", q3.fa.tachyons(orb), "roots equal",
                  vec == len(q3.roots_at(lat, h6)[0]), "fits", len(keep), "of", len(left),
                  sorted(keep)[:4], min(best.values()), round(time.time() - t0), "s", flush=True)
            left = keep or left


def sample(path, size):
    path, seen = Path(path), set()
    done = {json.loads(x)["key"] for x in path.read_text().splitlines()} if path.exists() else set()
    for name, c, par in cases():
        lat = High(par, c)
        key = repr(lat.key())
        if key in seen or key in done:
            continue
        seen.add(key)
        t0, stat, hits, most = time.time(), Counter(), [], Counter()
        assert np.abs(lat.x @ lat.g @ lat.i.T).max(1).min() > EPS    # no neutral currents
        for h6 in shifts(lat, size):
            rows = rd.scan(lat, h6, ("diag, diag",))
            stat["with a frame"] += bool(rows)
            for n in {r[3][0] for r in rows if not r[4] and len(set(r[3])) == 1}:
                most[n] += 1
            hits += [{"6 h": h6, "F": r[1], "roots": [int(i) for i in r[2]]} for r in rows
                     if not r[4] and set(r[3]) == {3}]
        row = {"key": key, "id": name, "c": c, "sample": size, **stat,
               "families": sorted(most.items()), "hits": hits, "seconds": round(time.time() - t0)}
        with path.open("a", encoding="utf8", newline="\n") as fh:
            fh.write(json.dumps(row) + "\n")
        print(name, key, dict(stat), sorted(most.items()), "hits", len(hits), row["seconds"], "s",
              flush=True)


if __name__ == "__main__":
    fit(int(sys.argv[2])) if sys.argv[1] == "fit" else sample(sys.argv[2], int(sys.argv[3]))
