"""Cheap tests for a relative of model P: valley of V in the 15 torus moduli at fixed m_{3/2},
then the one-loop masses of its brane scalars there with the Fayet-Iliopoulos term.

A model is (parent, embedding i, shifts j, k) of e6_fi_relatives.py. Everything is built from the
Hamiltonian enumeration (no labels of the right-moving torus are needed for the masses).
    python e6_fi_search.py DIR A B I J K [m]      parent (A, B), pair (I, J, K); P is 0 165 P
"""

import json
import math
import pickle
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from types import SimpleNamespace

import e6_model_p as mp
import e6_model_p_energy as en
import e6_parent_first as pf
import e6_valley_p_masses as vm
import e6_valley_p_quartic as vq
import numpy as np
import sympy as sp
import verify_610_hamiltonian as vh
from scipy.optimize import minimize

NAMES = {(-4, 0): "uc", (4, 0): "ubar", (2, 0): "dc", (-2, 0): "dbar", (1, 1): "Q", (-1, 1): "Qbar"}
LEPTON = {(0, 0): "N", (6, 0): "ec", (-6, 0): "ebar", (-3, 1): "L/Hd", (3, 1): "Hu/Lbar"}


def child(starts, key, pair):
    f = starts.folder / "scan.pkl"
    found = pickle.loads(f.read_bytes())[key]
    par = starts.parent(*key)
    if pair == "P":
        return mp.get(starts.folder)[0]
    i, j, k = pair
    return pf.Child(par, found[3][j], found[3][k], found[2][i])


def light_states(c, m):
    """The part of e6_region_masses.Model that the masses need: scalars S and fermions F."""
    big, a, b, weak = (np.array(x) for x in c.sm)
    out = SimpleNamespace(S=[], F=[], gi=c.gi)
    for s in range(4):
        for al in (0, 1):
            for (q, r), n in m.states(s, al).items():
                for sg in (1, -1) if s in (1, 2) else (1,):
                    x, h = sg * np.array(q) / 6, -sg * np.array(r) / 6
                    if abs(h[0]) not in (0, .5) or h[0] == -.5:
                        continue
                    la, lb, lw = x @ a, x @ b, x @ weak
                    y = round(6 * (x @ big) - 2 * (la + 2 * lb) - 3 * lw)
                    f = {"k": (sg * s % 6, al), "a": sg * s % 6, "al": al, "n": n, "q": x,
                         "L": np.r_[np.zeros(20), 36 * h[1:]], "Y": y,
                         "col": (round(la), round(lb)), "t3": round(lw)}
                    if h[0]:
                        out.F.append(f)
                    else:
                        out.S.append(f)
    out.neutral = {i for i, f in enumerate(out.S) if name(f) == "N"
                   and (f["a"] or np.abs(f["q"]).max() > 1e-9)}
    out.trace = sum(f["n"] * f["q"] for f in out.F)
    return out


def name(x):
    d = LEPTON if x["col"] == (0, 0) else NAMES
    return d.get((x["Y"], abs(x["t3"])), f"{x['col']}{x['t3']}({x['Y']})")


def lowest(e, p, y2, seconds=70, floor=-.012):
    """Descent of V with a limit of processor time; None if V falls below floor (a cusp)."""
    end = time.process_time() + seconds

    def f(q):
        v, g = e.free(q, y2)
        if v < 1e4 * floor or time.process_time() > end:
            raise StopIteration
        return v, g
    last = [p]
    for _ in range(6):
        try:
            r = minimize(f, p, jac=True, method="L-BFGS-B",
                         callback=lambda q: last.append(q.copy()),
                         options={"maxiter": 60, "gtol": 1e-6, "ftol": 1e-15})
        except StopIteration:
            return last[-1], False
        n = e.split(r.x)[1]
        moved, p = abs(r.x - p).max(), r.x.copy()
        p[:5] /= math.sqrt(-n)
        if moved < 1e-5:
            break
    return p, True


def height(e, t):
    """Smallest |x.t| over the null vectors x of the 5D charge lattice orthogonal to the roots of
    the Standard Model: small near a cusp, where another dimension opens."""
    maj = e.K + 2 * np.outer(e.K @ t, e.K @ t)
    u = np.round(pf.num(pf.fa._lll(maj)))
    x = np.round(vh.short(u @ maj @ u.T, np.zeros(8), 14.) @ u)
    x = x[(np.abs(np.einsum("ni,ij,nj->n", x, e.K, x)) < 1e-6) & x.any(1)]
    return np.abs(x @ e.K @ t).min() if len(x) else 3.


def starts_at(e, y2, count, seed=0):
    """Points far from the cusps with the Standard Model group, the lowest V first."""
    rng, out = np.random.default_rng(seed), []
    t0, al0 = e.point("zero")
    p0 = np.r_[e.fr @ t0, e.fr @ (al0 - e.a0)]
    for _ in range(count):
        p, h = p0.copy(), 0.
        for k in range(150):
            q = p.copy()
            q[:5] += rng.normal(size=5) * (.5 if k < 60 else .12) * np.abs(p[:5]).mean()
            n = e.split(q)[1]
            if n > -1e-3:
                continue
            q[:5] /= math.sqrt(-n)
            new = height(e, e.split(q)[0])
            if new > h - .01:
                p, h = q, new
        for _ in range(6):
            q = np.r_[p[:5], p[5:] + rng.normal(size=5) * (1 if _ else 0)]
            t, _n, al = e.split(q)
            out.append((e.V(t, al, y2, .2, False), h, q))
    return sorted(out, key=lambda z: z[0])


def plane(c, e, t, al, y2, d=120):
    """Rational plane near (t, al) with the same massless 5D fields."""
    _, _, x = e.tower(t, .05)
    zero = [r for r in x.tolist() if any(r) and abs(np.array(r) @ t) < 1e-5]
    rows = []
    for r in zero:
        if sp.Matrix([*rows, r]).rank() > len(rows):
            rows.append(r)
    s = sp.Matrix(rows)
    ph = [int(round(float(np.array(r) @ al))) for r in rows]
    ns = sp.Matrix([list(v) for v in s.nullspace()])
    nf = pf.num(ns)

    def near(y):
        z = np.linalg.lstsq(nf.T, y, rcond=None)[0]
        return sp.Matrix([[sp.Rational(int(round(d * v)), d) for v in z]]) * ns
    part = (s.pinv() * sp.Matrix(ph)).T
    tq, aq = near(t), part + near(al - pf.num(part)[0])
    g = c.par.form
    nb = sp.Matrix([[sp.Rational(int(round(24 * v)), 24) for v in r] for r in e.b.to_k])
    ng = nb * g * nb.T
    nn = sp.Matrix([list(map(int, c.null))]) * c.nb * g * nb.T
    a = sp.Matrix.vstack(sp.Matrix(e.b.lift.tolist()), nn)
    a = sp.Matrix.vstack(a, a.nullspace()[0].T)
    w2 = a.LUsolve(sp.Matrix([*tq, 0, 0])).T
    w1 = a.LUsolve(sp.Matrix([*aq, 1, 0])).T
    nc = nn * ng.inv()
    w1 += (-1 / sp.Rational(y2) - (w1 * ng * w1.T)[0]) / 2 * nc
    w2 -= (w1 * ng * w2.T)[0] * nc
    tf, af = pf.num(tq)[0], pf.num(aq)[0]
    return sp.Matrix.vstack(w1, w2) * nb, tf / math.sqrt(-tf @ e.K @ tf), af


def short(self, basis, p0, bound):
    """vq.Exchange.short with the coordinates of p0 by least squares: the inverse of the majorant
    loses too many digits at some rational planes."""
    maj = self.m.gl + self.m.gr
    k = np.array(vh._lll(basis @ maj @ basis.T).tolist(), float) @ basis
    c = np.linalg.lstsq(k.T, p0, rcond=None)[0]
    assert abs(c @ k - p0).max() < 1e-8, abs(c @ k - p0).max()
    y = vh.short(k @ maj @ k.T, c - np.round(c), bound) @ k
    return y, np.array([np.einsum("ni,ij,nj->n", y, g, y) for g in (self.m.gl, self.m.gr)]).T


def soft(c, w, folder):
    """vm.Soft of the child at the plane w."""
    vq.Exchange.short = short
    old = mp.get, mp.model
    m = c.model(w)
    st = light_states(c, m)
    mp.get, mp.model = (lambda _: (c, {"here": w})), (lambda _: st)
    try:
        return vm.Soft(folder, "here")
    finally:
        mp.get, mp.model = old


def table(s, mass, after=None):
    out = defaultdict(Counter)
    for i, v in mass.items():
        x = s.S[i]
        row = round(v[0] + v[1], 2), round(sum(v), 2), *(() if after is None else
                                                         (round(after[i], 2),))
        out[name(x), x["k"], round(v[2], 2)][row] += 1
    return out


def run(folder, key, pair, m=.3162):
    starts = pf.Starts(folder)
    tag = "P" if pair == "P" else "_".join(map(str, (*key, *pair)))
    sub, t0 = Path(folder) / tag, time.time()
    sub.mkdir(exist_ok=True)
    f = sub / "child.pkl"
    if not f.exists():
        c = child(starts, key, pair)
        f.write_bytes(pickle.dumps((c, c.generic())))
    c, w = pickle.loads(f.read_bytes())
    old, mp.get = mp.get, lambda _: (c, {"zero": w})
    e = en.Energy(sub)
    mp.get = old
    print(tag, "bulk ready", round(time.time() - t0), "s; neutral balance", e.b.neutral, flush=True)
    y2, best = m * m / 2, None
    todo = starts_at(e, y2, 12)
    print("  heights", [round(z[1], 2) for z in todo[::6]], f"{time.time() - t0:.0f} s", flush=True)
    for seed, (_, _, p) in enumerate([z for z in todo if z[1] > .5][:6]):
        p, done = lowest(e, p, y2)
        t, n, al = e.split(p)
        t = t / math.sqrt(-n)
        if not done:
            print("  start", seed, "stopped at", e.report(t, al, y2, .2),
                  f"{time.time() - t0:.0f} s", flush=True)
            continue
        v, grad = e.V(t, al, y2, .4, False), abs(e.full(t, al, y2)).max()
        h = e.hessian(t, al, y2)
        print("  start", seed, e.report(t, al, y2), "gradient", f"{grad:.0e}", "Hessian/1e-4",
              (1e4 * h).round(2).tolist(), f"{time.time() - t0:.0f} s", flush=True)
        if grad < 1e-5 and h[0] > -1e-6 and (best is None or v < best[0]):
            best = v, t, al, h
            break
    if best is None:
        print("  no valley found")
        return None
    v, t, al, h = best
    w, tf, af = plane(c, e, t, al, sp.Rational(1, 20))
    print("  rational point: shift", abs(tf - t).max().round(3), abs(af - al).max().round(3),
          f"V {e.V(tf, af, y2, .4, False):.4e}", flush=True)
    pf.report(c, w)
    x = soft(c, w, sub)
    s, mass = x.s, x.masses(m)
    on, vd, after = x.vacuum(mass, vm.neutral)
    print("  T^2", round(float(s.trace @ s.gi @ s.trace), 2), "ends", [round(float(
        u @ s.gi @ s.trace), 2) for u in x.trace], "neutral vevs", len(on), "V_D", round(vd, 2))
    rows = []
    for k, r in sorted(table(s, mass, after).items()):
        for z, n in sorted(r.items()):
            rows.append([k[0], *k[1], k[2], *map(float, z), n])
    quart = {}
    for ka, kb in (((5, 0), (3, 1)), ((5, 1), (3, 0))):
        for only in (True, False):
            z = x.x.flat(ka, kb, only)
            quart[str((ka, kb, "neutral B" if only else "any B"))] = [
                [round(float(z[0][0]), 4), name(s.S[z[0][1]])] if z else None, len(z)]
    print("  tree-level quartic, smallest sum of lambda |B|^2 on D-flat B (estimate)", quart)
    neg = [r for r in rows if r[0] != "N" and (r[5] < -1e-3 or r[6] < -1e-3)]
    print("  neutral [as below]", [r for r in rows if r[0] == "N"])
    print("  charged and negative [field, sector, q.T, soft, origin, with neutral vevs, number]")
    for r in neg:
        print("    ", r)
    (sub / "result.json").write_text(json.dumps(
        {"parent": key, "pair": pair, "m": m, "V": v, "hessian_min": float(np.sort(h)[1]),
         "plane": [[str(z) for z in r] for r in (w * c.nb.T * (c.nb * c.nb.T).inv()).tolist()],
         "T2": float(s.trace @ s.gi @ s.trace), "quartic": quart, "masses": rows, "negative": neg}))
    print("  time", round(time.time() - t0), "s", flush=True)
    return neg


def main():
    folder, a, b, *rest = sys.argv[1:]
    if rest[0] == "P":
        run(folder, (int(a), int(b)), "P", *map(float, rest[1:]))
    else:
        run(folder, (int(a), int(b)), tuple(map(int, rest[:3])), *map(float, rest[3:]))


if __name__ == "__main__":
    main()
