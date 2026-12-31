# ruff: noqa: E501, E701, E702, E731, E741, N803, N806, B007, B023
r"""build-w0: W, K and the gravitino mass at the vacua of M65 solved in build-m65three (report agents/opus-5.5-high/reports/build-w0.md)

read   : every stored vacuum: Newton until it stops, W, its error, W3 + 2 W6, the rank count; writes OUT
first  : the first products of nine fields that break the rule making W = 0
move   : W along the families of F = 0
mass   : K and the gravitino
tally  : distribution of W and of the gravitino
Run: DATA2=<folder with the build_m65three files> OUT=<json> PYTHONPATH=<that folder>:src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_w0.py <command>
"""
import collections
import json
import os
import sys
import time
from pathlib import Path

import build_m65two as K0
import numpy as np

SHARED = Path(os.environ.get("CORE_DATA", "."))


class Two:
    """a data folder that looks first in DATA2, then in the folder of the scripts, then in the shared one"""
    def __init__(s, first): s.d = [Path(os.environ["DATA2"]), Path(first), SHARED]
    def __truediv__(s, n): return next((d / n for d in s.d if (d / n).exists()), s.d[0] / n)


K0.B.HERE = Two(K0.B.HERE)
import build_m65three as T  # noqa: E402

OUT = Path(os.environ.get("OUT", "build_w0.json")); MP, CUT = 2.435e18, 1e-5


def vacua():
    """the stored points of the table (nothing drawn), with their system"""
    S = {}
    for k, d in json.loads(T.STORE.read_text()).items():
        n = k.split()[0]
        if n not in ("su3", "su2"): continue
        if n not in S: S[n] = T.Sol(n); S[n].low = []
        yield k, S[n], np.r_[np.array(d["re"]), np.array(d["im"])], d["look"]


def terms(s, p):
    """every product of the table at the point: exponents (rows) and values, of three and of six"""
    return [(I, c * p[I].prod(1)) for I, c in s.w.L]


def ranks(s, on, tm):
    """rank of n(product, field) over the products on, and with a column of ones; which fields are on is given"""
    o = {a: i for i, a in enumerate(on)}; rows = {tuple(sorted(x)) for I, _ in tm for x in I.tolist() if set(x) <= set(o)}
    A = np.zeros((len(rows), len(on)))
    for r, x in enumerate(rows): np.add.at(A[r], [o[a] for a in x], 1)
    rk = lambda M: int(np.linalg.matrix_rank(M, tol=1e-9)) if M.size else 0
    return len(rows), rk(A), rk(np.c_[A, np.ones(len(rows))])


def size(p, x):
    """gravitino over W (GeV, without e^(K/2)) and W/M_P^3 over W, at 1/alpha = x"""
    g, k = T.scale_(x); u = T.G.scale(x)[1]; return g * u**3 / k / MP**2, g * u**3 / k / MP**3


def read(secs="50"):
    """W at each stored vacuum; goes on where it stopped"""
    D = json.loads(OUT.read_text()) if OUT.exists() else {}; t0 = time.time()
    for k, s, z, look in vacua():
        if k in D: continue
        if time.time() - t0 > float(secs): break
        f0 = float(abs(s.f(z)[len(s.J):len(s.J) + 2 * s.nF]).max()); z1, _ = T.Z.newton(s, z, 1.5, 30); r1, r0 = abs(s.f(z1)).max(), abs(s.f(z)).max()
        if r1 < r0: z = z1
        p = s.p(z); r = s.f(z); q = len(s.J); F = s.w.grad(p); tm = terms(s, p); W3, W6 = (complex(v.sum()) for _, v in tm); big = float(sum(abs(v).sum() for _, v in tm)); top = [float(abs(v).max()) for _, v in tm]
        err = float((abs(p) * abs(F)).sum() + 4e-16 * big); on = np.nonzero(abs(p) > CUT)[0].tolist()
        D[k] = dict(F0=f0, F=float(abs(r[q:q + 2 * s.nF]).max()), D=float(abs(r[:q]).max()), moved=float(abs(z - np.r_[s.p(z).real[s.E_], s.p(z).imag[s.E_]]).max()), W3=[W3.real, W3.imag], W6=[W6.real, W6.imag], err=err, sum=big, top=top, on=len(on), rank=ranks(s, on, tm), hat=float(abs(p).max()), rms=float(np.sqrt((abs(p[on])**2).mean())), least=float(abs(p[on]).min()))
    OUT.write_text(json.dumps(D)); print(len(D), "vacua read", round(time.time() - t0), "s")


def tally(x="14.5"):
    D = json.loads(OUT.read_text()); C = collections.Counter; f = size(None, float(x)); print("vacua", len(D), "| 1/alpha", x, "gravitino/W", f"{f[0]:.2e} GeV", "W/MP^3 per unit", f"{f[1]:.3f}")
    q = lambda v: " ".join(f"{a:.1e}" for a in np.percentile(v, [0, 10, 25, 50, 75, 90, 100])) if len(v) else "-"
    for n in ("su3", "su2"):
        L = [d for k, d in D.items() if k.startswith(n)]; W = np.array([abs(complex(*d["W3"]) + complex(*d["W6"])) for d in L]); e = np.array([d["err"] for d in L]); two = np.array([abs(complex(*d["W3"]) + 2 * complex(*d["W6"])) for d in L]); free = np.array([d["rank"][2] > d["rank"][1] for d in L])
        print(n, len(L), "| F", q([d["F"] for d in L]), "| D", q([d["D"] for d in L])); print("   error of W", q(e), "| |W3+2W6|", q(two)); print("   sum |T|", q([d["sum"] for d in L])); print("   rank count allows W / forbids", C(free.tolist()), "| W above 10 errors", C((W > 10 * e).tolist()), "crossed (allowed, above)", C(zip(free.tolist(), (W > 10 * e).tolist(), strict=True)))
        print("   |W| all", q(W)); print("   |W| where allowed", q(W[free])); print("   |W| where forbidden", q(W[~free]))


def rank2(R):
    """rank without and with the column of ones (last column of R)"""
    if not len(R): return 0, 0
    f = lambda M: int((np.linalg.eigvalsh(M.T @ M) > 1e-7).sum()); R = np.unique(R, axis=0); return f(R[:, :-1]), f(R)


def first(secs="55"):
    """for the vacua whose count forbids W: does a product of nine fields that the charges and planes allow break the rule?  by class: ttt U^6 (exact rule), six t U^3 (tested not zero in build-allorders), the rest with fields of the second turn (allowed, strength not computed); pure U^9 and nine t left out"""
    D = json.loads(OUT.read_text()); t0 = time.time(); last = None; tot = collections.defaultdict(collections.Counter)
    for k, s, z, _ in vacua():
        n = k.split()[0]
        if time.time() - t0 > float(secs): print("stopped at", k); break
        if n != last:
            w = T._nine(n); g = s.v.g; last = n; I = w.W[3][0]; I = I[(I < w.n0).all(1)]
            kind = lambda m: "U" if len(g.name[m][0]) == 1 else "q" if "q" in str(g.name[m][0]) else "t"
            kk = np.array([[sum(kind(m) == c for m in w.T[i][0]) for c in "Utq"] for i in range(w.n0)]); U, t, q = kk[I].sum(1).T; cls = {"ttt U6": (t == 3) & (U == 6), "t6 U3": (t == 6) & (U == 3), "with q": q > 0}
        d = D[k]
        if d["rank"][2] > d["rank"][1]: continue
        p = s.p(z); on = np.nonzero(abs(p) > CUT)[0].tolist(); o = {a: i for i, a in enumerate(on)}; m_ = len(on)
        def row(x):
            r = np.zeros(m_ + 1); r[m_] = 1
            for a in x: r[o[a]] += 1
            return r
        base, dif = np.zeros((w.n0, m_ + 1)), {}
        for i in range(w.n0):
            L = [row(x) for x in w.T[i][1] if all(a in o for a in x)]
            if L: base[i] = L[0]; dif[i] = [y - L[0] for y in L[1:]]
        R = [row(x) for J, _ in terms(s, p) for x in J.tolist() if all(a in o for a in x)]; R = np.array(R) if R else np.zeros((0, m_ + 1)); live = np.array([i in dif for i in range(w.n0)]); ok = live[I].all(1); res = {}
        for c, sel in (("ttt U6", cls["ttt U6"]), ("+ t6 U3", cls["ttt U6"] | cls["t6 U3"]), ("+ q", cls["ttt U6"] | cls["t6 U3"] | cls["with q"])):
            J = I[ok & sel]; B = base[J].sum(1); B[:, m_] = 1 if len(J) else 0; X = [y for i in np.unique(J) for y in dif[i]]; Y = np.vstack([R, B, *([np.array(X)] if X else [])]); a, b = rank2(Y); res[c] = [len(J), b > a]
        d["nine"] = res; off = d["sum"] < 1e-10
        for c, (x, y) in res.items(): tot[n, "all products off" if off else "products on"][c, "breaks" if y else "present, does not break" if x else "none"] += 1
    OUT.write_text(json.dumps(D))
    for a, b in tot.items(): print(a, dict(b))
    print(round(time.time() - t0), "s")


def move(step="0.15", n="3", secs="50"):
    """W is the same at every point of a connected family of F = 0: each vacuum with W not zero (and twenty with zero) is shaken at random and brought back to F = 0 alone, with nothing said about D"""
    D = json.loads(OUT.read_text()); w = lambda d: abs(complex(*d["W3"]) + complex(*d["W6"])); z0 = [k for k, d in D.items() if w(d) < 1e-9 and d["sum"] > .1][:20]; h = np.random.default_rng(7); worst = [0.0, 0.0]; far = []; lost = jump = 0; t0 = time.time()
    for k, s, z, _ in vacua():
        if w(D[k]) < 1e-9 and k not in z0: continue
        if time.time() - t0 > float(secs): print("stopped at", k); break
        W0 = complex(*D[k]["W3"]) + complex(*D[k]["W6"]); p0 = s.p(z); E = s.E_
        for _ in range(int(n)):
            p = p0.copy(); p[E] *= 1 + float(step) * (h.normal(size=len(E)) + 1j * h.normal(size=len(E))); e = 1.0
            for _ in range(40):
                F = s.w.grad(p)[s.ev]; e = float(abs(F).max())
                if e < 1e-14: break
                p[E] -= np.linalg.lstsq(s.w.hess(p)[np.ix_(s.ev, E)], F, rcond=1e-6)[0]
            dW = abs(sum(complex(v.sum()) for _, v in terms(s, p)) - W0); i = int(w(D[k]) > 1e-9)
            if e > 1e-12: lost += 1
            elif dW > 1e-6: jump += 1
            else: worst[i] = max(worst[i], dW); far.append(float(np.linalg.norm(p - p0) / np.linalg.norm(p0)))
    print("brought back", len(far), "| not converged", lost, "| ended in another family", jump, "| largest change of W: zeros", f"{worst[0]:.0e}", "not zero", f"{worst[1]:.0e}", "| fields moved min median max", [f"{q:.0%}" for q in np.percentile(far, [0, 50, 100])], round(time.time() - t0), "s")


def mass(x="14.5"):
    """gravitino = e^(K/2) |W| / M_P^2 for the vacua with W not zero, K = sum |field|^2 (first term), and the error of the zeros"""
    D = json.loads(OUT.read_text()); x = float(x); g, k = T.scale_(x); u = T.G.scale(x)[1] / MP * k ** (-1 / 3); f = size(None, x)[0]; L, z = [], []
    for key, s, y, _ in vacua():
        d = D[key]; W = abs(complex(*d["W3"]) + complex(*d["W6"])); K = float((abs(s.p(y)) ** 2).sum()) * u * u; hat = d["hat"] * k ** (-1 / 3); (L if W > 1e-9 else z).append((key, W, K, hat, f * W * np.exp(K / 2), f * d["err"], d["hat"] ** 3))
    for a in sorted(L, key=lambda a: a[1]): print(f"{a[0]:32s} |W| {a[1]:.4f} K {a[2]:.2f} largest value/string {a[3]:.2f} gravitino {a[4]:.1e} GeV")
    print("zeros", len(z), "error in the gravitino (GeV): median", f"{np.median([a[5] for a in z]):.0e}", "largest", f"{max(a[5] for a in z):.0e}", "| K median", round(float(np.median([a[2] for a in z])), 2)); print("largest value/string: zeros min median max", [round(float(q), 2) for q in np.percentile([a[3] for a in z], [0, 50, 100])], "| not zero", [round(float(q), 2) for q in np.percentile([a[3] for a in L], [0, 50, 100])])


if __name__ == "__main__": globals()[sys.argv[1]](*sys.argv[2:])
