# ruff: noqa: E501
"""Walk along the space of vacua of content 28: F = D = 0 in all 67 even fields at every step (a2cubed-28-joint).

One draw of the unknown coefficients of W (degree <= K, cubic ones exact) is fixed. Start: a set of vevs, solved and then relaxed
in all fields (a2cubed_28_joint_relax.py). Step: along the directions in which the F and D equations hardly change (null vectors of
their Jacobian), then the equations are solved again. Accepted by the penalties of a2cubed_28_joint.judge, averaged over a few
draws of the coefficients of masses and Yukawas, plus penalties for |v| > 0.3 and mu > 1e-8; the temperature falls to zero.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE TABLE.pkl POOL.json|- NUMBER|V24|S20 K SEED SECONDS OUT.json NAME
     ... python FILE TABLE.pkl higher OUT.json NAME K1 [DRAWS]
     ... python FILE TABLE.pkl onward|more OUT.json NAME SECONDS NEW_NAME
     ... python FILE summary OUT.json
"""

import json
import sys
import time
from pathlib import Path

import a2cubed_28_joint as jt
import a2cubed_28_joint_relax as rx
import a2cubed_28_susybreak_full as fu
import numpy as np
from scipy.sparse import csr_matrix

FLAT, CUT, GOOD = 1e-6, 1e-8, 1e-20


class Fast(fu.Full):
    """The same F terms from logarithmic derivatives; a zero vev counts as 1e-30."""

    def __init__(self, k):
        super().__init__(k)
        self.vac.space = [csr_matrix(np.where(np.abs(s) > 1e-14, s, 0)) for s in self.vac.space]   # degree 10: 25,107 monomials

    def f(self, v, k):
        if getattr(self, "seen", None) is not self.x:
            self.seen, self.fac, self.xf, self.xd = self.x, self.pad(np.asarray(self.x)), np.asarray(self.x, float), np.asarray(self.x).sum(1)
            self.xx = self.xf * (self.xf - 1)
        u = np.where(np.abs(v) < 1e-30, 1e-30, v)
        t = self.c * np.append(u, 1)[self.fac].prod(1) * (self.xd <= k)
        g = t @ self.xf
        h = self.xf.T @ (t.real[:, None] * self.xf) + 1j * (self.xf.T @ (t.imag[:, None] * self.xf))
        np.fill_diagonal(h, t @ self.xx)
        return g / u, h / np.outer(u, u)


def real(v):
    return np.r_[v.real, v.imag]


def flat(m, v, k):
    """Orthonormal directions along which the equations change by less than FLAT per unit step (broken gauge phases included)."""
    s, vt = np.linalg.svd(m.residual(real(v), k)[1])[1:]
    s = np.r_[s, np.zeros(len(vt) - len(s))]
    return vt[s < FLAT]


def project(m, v, k, steps=12, cut=CUT, goal=GOOD / 100):
    """Newton steps with a pseudoinverse that ignores the exactly flat directions; (v, V)."""
    z, n, r = real(v), m.n, None
    for _ in range(steps):
        r, jac = m.residual(z, k)
        if (r**2).sum() < goal:
            break
        d = np.linalg.pinv(jac, rcond=cut) @ r
        z = z - d * min(1, 0.1 / np.abs(d).max())
        if np.abs(z).max() > 1.5:
            return v, np.inf
    r = m.residual(z, k)[0]
    return z[:n] + 1j * z[n:], float((r**2).sum())


def cost(J, v, seeds):
    num = rx.numbers(J, v, seeds)
    size = 15 * max(0, np.abs(v).max() - 0.3) + float(np.mean([0.5 * max(0, np.log10(r["mu"] + 1e-30) + 8) + 4 * max(0, 0.9 - r["top weight"]) for _, r in num]))   # mu <= 1e10 GeV
    return float(np.mean([sum(c.values()) for c, _ in num])) + size, num


def walk(J, m, v, k, seconds, rng, seeds, show=True):
    t0, n, ok = time.time(), 0, 0
    c, num = cost(J, v, seeds)
    best, step = (c, v, num), 0.05
    base = flat(m, v, k)
    print("  start cost", round(c, 2), "flat directions", len(base), "of which broken gauge phases", int(np.linalg.matrix_rank(m.Q[np.abs(v) > 1e-6], 1e-6)), flush=True)
    last = t0
    while (t := time.time() - t0) < seconds:
        temp = 0.7 * (1 - t / seconds) ** 2 + 0.02
        # weight by |v|: small vevs get small steps
        w = np.tile(np.abs(v) + 1e-3, 2)
        d = base.T @ (base @ (w * rng.normal(size=2 * m.n)))
        z = real(v) + step * d
        x, V = project(m, z[:m.n] + 1j * z[m.n:], k)
        n += 1
        if c > best[0] + 4:                                              # lost: back to the best vacuum
            v, c, step = best[1], best[0], 0.05
            base = flat(m, v, k)
            continue
        if V > GOOD:
            step = max(step * 0.9, 1e-3)
            continue
        cx, nx = cost(J, x, seeds)
        if cx < c - temp * np.log(rng.random() + 1e-300):
            v, c, ok, step = x, cx, ok + 1, min(step * 1.15, 0.5)
            base = flat(m, v, k)
            if c < best[0]:
                best = (c, v, nx)
        else:
            step = max(step * 0.96, 1e-3)
        if show and time.time() - last > 60:
            last = time.time()
            r = best[2][0][1]
            print("  ", round(t), "s", n, ok, "step", round(step, 4), "cost", round(c, 2), "best", round(best[0], 2), rx.pts(r), "forces", round(r["forces"], 1), round(r["forces above need"], 1), "mu", f"{r['mu']:.0e}", "|v|", round(np.abs(best[1]).max(), 2), flush=True)
    return best


def start(J, m, on, y, top, k, seed):
    """Draw of W and the vacuum relaxed from the set, before the walk; the same for the same seed."""
    rng = np.random.default_rng(int(seed))
    small = jt.Vacuum(m.e, on, 3)
    small.top = min(top, k - 1)
    off = np.setdiff1d(np.arange(m.n), on)
    x, c = m.draw(rng)
    ok = x[:, off].sum(1) <= 1
    v0 = small.near(rng, np.sqrt(y), (x[ok], c[ok]), 4)
    r = rng.normal(size=m.n) + 1j * rng.normal(size=m.n)
    return m.solve(v0 + 1e-7 * r, k, None, 500)[0], rng


def coefficients(m, seed):
    """{exponents: coefficient} of the draw of W that `start` makes with this seed."""
    x, c = m.draw(np.random.default_rng(seed))
    return {tuple(np.asarray(a, int)): b for a, b in zip(x, c, strict=True)}


def lift(big, old, seed):
    """A draw of W to a higher degree that keeps the coefficients `old`."""
    big.draw(np.random.default_rng(seed))
    new = np.array([old.get(tuple(np.asarray(a, int)), b) for a, b in zip(big.x, big.c, strict=True)])
    t = np.nonzero(big.x)[0]
    f = (new / big.c)[t]
    big.mult, big.mult2, big.c = big.mult * f, big.mult2 * f[big.r], new


def onward(table, out, name, seconds, new, draws=2):
    """The walk goes on at the higher degree, from the first vacuum that `higher` stored."""
    q = json.loads(Path(out).read_text())
    rec, J = q[name], jt.Joint(table)
    h, m = rec["higher degree"][0], fu.Full(rec["degree of W"])
    old, k = coefficients(m, rec["seed"]), h["degree"]
    m = Fast(k)
    lift(m, old, 1000)
    v, V = project(m, np.array([complex(*z) for z in h["v"]]), k, 40)
    print("degree", k, "V", f"{V:.0e}", flush=True)
    finish(J, m, walk(J, m, v, k, float(seconds), np.random.default_rng(7), range(int(draws))), k, range(int(draws)), out, new, {"continues": name, "seed": rec["seed"], "set at the start": rec["set at the start"]})


def more(table, out, name, seconds, new, draws=2, seed=11):
    """The walk goes on from a stored vacuum, with the same W."""
    rec, J = json.loads(Path(out).read_text())[name], jt.Joint(table)
    k = rec["degree of W"]
    m = Fast(k)
    coefficients(m, rec["seed"])
    v, V = project(m, np.array([complex(*z) for z in rec["v"]]), k, 40)
    print("degree", k, "V", f"{V:.0e}", flush=True)
    finish(J, m, walk(J, m, v, k, float(seconds), np.random.default_rng(int(seed)), range(int(draws))), k, range(int(draws)), out, new, {"continues": name, "seed": rec["seed"], "set at the start": rec["set at the start"]})


def higher(table, out, name, k1, draws=3):
    """Does a vacuum of the walk survive the next degrees of W? The coefficients up to its degree stay, the higher ones are drawn.
    The vacuum is solved again from the same point; prints the largest shift of a vev, V, and the points."""
    q = json.loads(Path(out).read_text())
    rec = q[name]
    J, k, k1 = jt.Joint(table), rec["degree of W"], int(k1)
    m, big = Fast(k), Fast(k1)
    old = coefficients(m, rec["seed"])
    v = np.array([complex(*z) for z in rec["v"]])
    assert (m.residual(real(v), k)[0] ** 2).sum() < 1e-18
    rec["higher degree"] = []
    for d in range(int(draws)):
        lift(big, old, 1000 + d)
        assert np.abs(big.f(v, k)[0]).max() < 1e-9
        f0 = float(np.abs(big.f(v, k1)[0]).max())
        w, V, _, _ = big.solve(v, k1, None, 300 if k1 < 10 else 60)
        x1, V1 = project(big, w, k1, 40)
        if V1 < V and np.abs(x1).max() < 0.7:
            w, V = x1, V1
        num = rx.numbers(J, w, range(100, 106))
        rec["higher degree"].append({"degree": k1, "largest F before": f0, "V": V, "largest shift": float(np.abs(np.abs(w) - np.abs(v)).max()), "largest vev": float(np.abs(w).max()),
                                     "v": [[float(z.real), float(z.imag)] for z in w], "draws of masses": [{**r, "points": rx.pts(r)} for _, r in num]})
        print(name, "degree", k1, f"F before {f0:.0e} V {V:.0e} shift {np.abs(np.abs(w) - np.abs(v)).max():.1e} |v| {np.abs(w).max():.2f}", flush=True)
        for _, r in num:
            print("   ", rx.pts(r), {a: r[a] for a in ("light", "mu", "need", "p5, p6", "forces", "forces above need", "top weight")}, flush=True)
    Path(out).write_text(json.dumps(q, separators=(",", ":"), default=float) + "\n")


def summary(out):
    """Medians over the draws of masses that the walk did not see, and the fraction that passes (or nearly) points 3 to 12."""
    show = {"mu": lambda r: r["mu"], "top weight": lambda r: r["top weight"], "forces": lambda r: r["forces"], "forces above the proton's m_S": lambda r: r["forces above need"],
            "log m_S needed": lambda r: r["need"], "log rate over limit, dim 6": lambda r: r["p5, p6"][1], "top": lambda r: r["yu"][2], "charm/top": lambda r: r["yu"][1] / r["yu"][2],
            "up/top": lambda r: r["yu"][0] / r["yu"][2], "bottom/top": lambda r: r["yd"][2] / r["yu"][2], "strange/bottom": lambda r: r["yd"][1] / r["yd"][2],
            "tau/bottom": lambda r: r["ye"][2] / r["yd"][2], "sextet": lambda r: r["six, W3"][0], "weak triplet": lambda r: r["six, W3"][1],
            "lightest d, e, L": lambda r: min(r[k][0] for k in "deL")}
    for name, q in json.loads(Path(out).read_text()).items():
        rows = [r for r in q["draws of masses"] if not r["seen by the walk"]]
        p = np.array([r["points"] for r in rows])
        print(name, "| degree", q["degree of W"], "V", f"{q['V']:.0e}", "largest vev", round(q["largest vev"], 2), "draws", len(rows))
        print("   pass", (p == 2).mean(0).round(2).tolist(), "\n   pass or nearly", (p > 0).mean(0).round(2).tolist())
        print("  ", {k: float(f"{np.median([f(r) for r in rows]):.2g}") for k, f in show.items()})


def main(table, pool, number, k, seed, seconds, out, name, draws=2):
    J, k = jt.Joint(table), int(k)
    jt.so.invariants = jt.blocks_of_invariants
    if pool == "-":
        on, top = rx.OLD[number]
        y = np.full(len(on), 0.012)
    else:
        q = json.loads(Path(pool).read_text())[int(number)]
        on, y = q[1], np.array(q[3])
        top = jt.gates(J, np.isin(np.arange(J.n), on))[1]["n_F"]
    m, seeds, t0 = Fast(k), range(int(draws)), time.time()
    v, rng = start(J, m, on, y, top, k, seed)
    V = (m.residual(real(v), k)[0] ** 2).sum()
    print("relaxed: V", f"{V:.0e}", "|v|", np.abs(v).max().round(2), round(time.time() - t0), "s", flush=True)
    v, V = project(m, v, k, 60)
    print("Newton: V", f"{V:.0e}", "|v|", np.abs(v).max().round(2), round(time.time() - t0), "s", flush=True)
    if V > GOOD:
        return
    finish(J, m, walk(J, m, v, k, float(seconds), rng, seeds), k, seeds, out, name, {"set at the start": on, "seed": int(seed)})


def finish(J, m, best, k, seeds, out, name, more):
    """Stores the best vacuum with its numbers for the draws seen by the walk and for twelve new ones."""
    c, v, _ = best
    x, V = project(m, v, k, 60, CUT / 100, 1e-28)                         # polish
    if V < (m.residual(real(v), k)[0] ** 2).sum() and np.abs(np.abs(x) - np.abs(v)).max() < 0.02:
        v = x
    rec = more | {"degree of W": k, "V": float((m.residual(real(v), k)[0] ** 2).sum()), "cost": c, "largest vev": float(np.abs(v).max()),
           "rank": int(np.linalg.matrix_rank(m.Q[np.abs(v) > 1e-6], 1e-6)), "v": [[float(z.real), float(z.imag)] for z in v], "draws of masses": []}
    for i, (_, r) in enumerate(rx.numbers(J, v, [*seeds, *range(100, 112)])):
        rec["draws of masses"].append({**r, "points": rx.pts(r), "seen by the walk": i < len(seeds)})
        print("  ", "seen" if i < len(seeds) else "new ", rx.pts(r), {q: r[q] for q in ("light", "mu", "six, W3", "need", "p5, p6", "forces", "forces at", "forces above need", "yu", "yd", "ye", "top weight")}, flush=True)
    p = Path(out)
    old = json.loads(p.read_text()) if p.exists() else {}
    old[name] = rec
    p.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")


if __name__ == "__main__":
    summary(sys.argv[2]) if sys.argv[1] == "summary" else {"higher": higher, "onward": onward, "more": more}[sys.argv[2]](sys.argv[1], *sys.argv[3:]) if sys.argv[2] in ("higher", "onward", "more") else main(*sys.argv[1:])
