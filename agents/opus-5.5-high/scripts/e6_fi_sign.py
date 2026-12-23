"""Sign and size of the Fayet-Iliopoulos (FI) term of the anomalous U(1), checked on our own models.

For a supersymmetric model the one-loop mass of a massless scalar of charge q is
    m^2 = g^2 M_s^2/(48 pi^2) F q.T,  F = (3/pi) int_F d^2 tau/tau_2^2 I(tau) / T ,
    I(tau) = sum over left movers (all levels n) and right Ramond ground states of
             (chirality) (charge) qq^n = T + 0 qq + ...
T = Tr q over the left-handed fermions. I has weight 0 and no pole, so it must be constant.

    level     T_1 = coefficient of qq: must vanish (24 left oscillators, all momenta) if the string
              integral is the massless trace times int_F d^2 tau/tau_2^2 = pi/3
    gs        12 sum q_a q_b q_c = T_a g_bc + ...: sign of the axion coupling against Tr q
    susy      36 supersymmetric models for each of the 14 parents: is there a D-flat direction
              sum w q = -T (right sign) or = +T (wrong sign), w >= 0, with their chiral fields?
              Then the same with fields neutral under the Standard Model for every embedding kept.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python .../e6_fi_sign.py DIR COMMAND
"""

import functools
import itertools
import pickle
import sys
from collections import Counter, defaultdict

import e6_parent_first as pf
import numpy as np
import verify_610_hamiltonian as vh
from scipy.optimize import linprog


def oscillators(odd, level):
    """[(number, theta eigenvalue)] of the 24 transverse left oscillators at N = level <= 2."""
    n = int(round(2 * level))
    return [] if abs(2 * level - n) > 1e-6 or n < 0 else partition(odd, n)


@functools.cache
def partition(odd, n):
    out = Counter({(0, 1): 1})                                    # (2 N, sign) -> number
    for step, count, sign in ((2, 16, 1), (4, 16, 1), *(((1, 8, -1), (3, 8, -1)) if odd else
                                                       ((2, 8, -1), (4, 8, -1)))):
        for _ in range(count):
            new = Counter()
            for (k, s), c in out.items():
                j = 0
                while k + j * step <= n:
                    new[k + j * step, s * sign**j] += c
                    j += 1
            out = new
    return [(out[n, s], s) for s in (1, -1) if out[n, s]]


class Susy(pf.Generic):
    def chiral(self, h, level=0):
        """{(sector, 6 q): signed number}: level 0, left-handed chiral multiplets without gauginos;
        level 1, chirality-weighted states with left energy 1 and right Ramond ground state."""
        self.h = h
        k = {a: self.deg[1] * self._constant(a) for a in (2, 3)}
        out, old = defaultdict(complex), dict(self.el)
        for a in range(4):
            self.el = {b: x - level for b, x in old.items()}
            p = self.points(a)
            self.el = old
            l2, r2 = pf.norms(p, self.gl), pf.norms(p, self.gr)
            q = np.round(6 * p @ self.g @ self.ib.T).astype(int)
            fixed = np.abs(p @ self.act - p).max(1) < pf.EPS
            gauss = self.gauss(a, p - a * h) if a > 1 else None
            for r, er in self.right(a, 0, 0.):
                s = -int(round(2 * r[0]))
                if abs(s) != 1 or (a in (0, 3) and s < 0):
                    continue
                if a == 0 and abs(abs(r[1:].sum()) - 1.5) < 1e-6:
                    continue                                      # gaugino
                for i in np.flatnonzero(np.abs(er + r2 / 2) < pf.EPS):
                    for n, sg in oscillators(a % 2, level - l2[i] / 2 - self.el[a]):
                        th = vh.e(p[i] @ self.g @ h - r @ self.v) * sg
                        t = k[a] * gauss[i] * th if a > 1 and fixed[i] else 0
                        tr = (sum(th**b for b in range(6)) / 6, self.deg[1],
                              (self.deg[2] + t) / 2, (self.deg[3] + 2 * np.real(t)) / 3)[a]
                        out[a, tuple(int(s * x) for x in q[i])] += n * tr
        res = {x: round(c.real) for x, c in out.items()}
        assert all(abs(c - res[x]) < 1e-4 for x, c in out.items())
        return {x: n for x, n in res.items() if n}


def trace(states):
    return sum(n * np.array(q) for (_, q), n in states.items()) / 6


def flat(q, t):
    """Is there w >= 0 with sum w q = t?"""
    if not len(q):
        return not np.abs(t).max() > 1e-9
    return linprog(np.zeros(len(q)), A_eq=q.T, b_eq=t, bounds=(0, None), method="highs").status == 0


def is_neutral(q, e):
    """q (rows, pairings with I') neutral under the roots of colour and weak and under Y."""
    f, a, b, k = (np.array(x) for x in e)
    y = q @ f - (q @ a + 2 * (q @ b)) / 3 - q @ k / 2
    return (np.abs(np.stack([q @ a, q @ b, q @ k, y])).max(0) < 1e-6)


def spectra(starts):
    """{parent: [(shift x, chiral states)]}, cached in DIR/susy_states.pkl."""
    f = starts.folder / "susy_states.pkl"
    out = pickle.loads(f.read_bytes()) if f.exists() else {}
    for key in pf.PARENTS:
        if key not in out:
            par = starts.parent(*key)
            gen = Susy(par.space)
            h0 = gen.h.copy()
            out[key] = [(x, gen.chiral(h0 + x / 2 @ gen.ib)) for x in pf.shifts(par)]
            f.write_bytes(pickle.dumps(out))
            print("spectra", key, flush=True)
    return out


def susy(starts):
    total, sm, spec = Counter(), Counter(), spectra(starts)
    for key in pf.PARENTS:
        par = starts.parent(*key)
        here, stm = Counter(), Counter()
        emb = pf.embeddings(par.g, par.h6)
        for x, st in spec[key]:
            t, q = trace(st), np.array([z for _, z in st]) / 6
            if np.abs(t).max() < 1e-9:
                here["T = 0"] += 1
                continue
            here["right sign", flat(q, -t), "wrong sign", flat(q, t)] += 1
            for e in emb:
                if e[0] @ par.g @ x % 2 == 0:
                    n = q[is_neutral(q, e)]
                    stm["right", flat(n, -t), "wrong", flat(n, t)] += 1
        print(key, dict(here), "neutral under the SM:", dict(stm), flush=True)
        total += here
        sm += stm
    print("all", dict(total), "\nneutral", dict(sm))


def level(starts):
    for key in pf.PARENTS[4:7]:
        par = starts.parent(*key)
        gen = Susy(par.space)
        h0 = gen.h.copy()
        for x in pf.shifts(par)[:3]:
            h = h0 + x / 2 @ gen.ib
            a, b = gen.chiral(h), gen.chiral(h, 1)
            print(key, "T", trace(a).round(6).tolist(), "level 1: states",
                  sum(abs(n) for n in b.values()), "largest charge trace",
                  np.abs(trace(b)).max(), "by sector",
                  [round(float(np.abs(sum((n * np.array(q) for (s, q), n in b.items() if s == a0),
                                          np.zeros(14))).max() / 6), 3) for a0 in range(4)],
                  flush=True)


def gs(starts):
    worst, traces, spec = 0., [], spectra(starts)
    for key in pf.PARENTS:
        par = starts.parent(*key)
        for _, st in spec[key]:
            q, n, t = np.array([z for _, z in st]) / 6, np.array(list(st.values())), trace(st)
            c = 12 * np.einsum("n,ni,nj,nk->ijk", n, q, q, q)
            g = par.g.astype(float)
            d = np.einsum("i,jk->ijk", t, g)
            worst = max(worst, np.abs(c - d - d.transpose(1, 0, 2) - d.transpose(1, 2, 0)).max())
            traces.append(float(t @ np.linalg.inv(g) @ t))
    print("Green-Schwarz with a positive coefficient, largest violation", worst,
          "T^2", dict(Counter(np.round(traces, 3).tolist())))


def main():
    assert set(itertools.islice(sys.argv, 2, 3)) <= {"level", "gs", "susy"}, __doc__
    globals()[sys.argv[2]](pf.Starts(sys.argv[1]))


if __name__ == "__main__":
    main()
