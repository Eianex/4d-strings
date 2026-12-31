# ruff: noqa: B023, E501, E701, E702, E731, E741
r"""build-lift: is there a field that lifts the brake inside a string of ours?  (report build-lift.md)

M68 = the stored vacuum of build_quiet.py (branch build-planefam @ 35018a7b until it is integrated).
hand    : the conditions on a lifter in numbers
linear  : M68: every even field, its largest term with one of it and values of the point, counted term by term
turned  : M68: the same after the hidden SU(2) that relates the four pairs of components has been used (W does not change under it)
brackets: M68: the terms of order 21 by their content in pairs; which can be different from zero when F = 0
triplets: M68: masses of the hidden triplets in the turned point
dterm   : M68: the shift of the scalar masses that the field 39 would give through the broken U(1)s
m65     : the stored points of M65
induced : M68: the constant once the heavy fields have moved;  group: discrete charges kept by the three stored points
parities: baryon, lepton or matter parity with both joins and a top on, M68 and M65
Run: LIFT=<folder with build_quiet.py and its data> PYTHONPATH=src:agents/opus-5.5-high/scripts python build_lift.py <command>...
"""
import collections
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(os.environ.get("LIFT", Path(__file__).resolve().parents[1] / "data"))
if "LIFT" in os.environ: sys.path.append(str(HERE))
import build_sisters as B  # noqa: E402

B.HERE, B.STORE = HERE, HERE / "build_sisters_points.json"
import build_quiet as Q  # noqa: E402

MP = Q.MP
PAIRS = {"a": (136, 137), "b": (245, 246), "c": (366, 365), "d": (152, 153)}     # components 1 and 2; c is the opposite doublet
br = lambda x, y: x[0] * y[1] - x[1] * y[0]


def turn(v):
    """the SL(2, C) turn that leaves one component in a, b, c and d (d keeps its invariant part): same W"""
    V = dict(zip(v.on, v.val, strict=True)); a, b, c, d = (np.array([V[i] for i in PAIRS[k]]) for k in "abcd"); n = np.linalg.norm
    z = dict(F127=abs(b @ c), F258=abs(a @ c), ab=abs(br(a, b)), dc=abs(d @ c), da=abs(br(d, a)), db=abs(br(d, b)))
    for i in (137, 246, 366, 152): V.pop(i)
    V[136], V[245], V[365], V[153] = n(a), n(b), n(c), br(d, a) / n(a)
    v.on = sorted(V); v.val = np.array([V[i] for i in v.on], complex); v.S = abs(v.val); return z


def hand():
    from build_brake import point
    print("gravitino, 1/alpha 23, two copies: F_X in GeV^2, sqrt F, |W0| and f in string units, values of 0.37 in each")
    for m in (1e6, 1e7, 1e8):
        x = 23; s = x / 8 / np.pi; Ms = point(x, 3)[3]; W = m * np.sqrt(2 * s) * MP**2 / Ms**3; f = 1.69 * W * Ms / MP; F = np.sqrt(3) * m * MP; n = lambda z: round(np.log(z) / np.log(0.37), 1)
        print(f"  {m:.0e}: F {F:.1e}, sqrt F {F**0.5:.1e} GeV, W0 {W:.1e} ({n(W)}), f {f:.1e} ({n(f)}); mass of X from a heavy pair at 1e17 and 1e16 GeV, coupling 1, over the gravitino: {F / 1e17 / 4 / np.pi / m:.1f} {F / 1e16 / 4 / np.pi / m:.0f}")


def linear():
    v = Q.sol()
    for a in v.even:
        n, z = Q.big(v, (a,), 6); print("  ", v.lab(a), f"on {v.S[v.on.index(a)]:.4f}" if a in v.on else "OFF", "| largest linear term: values", n, f"size {abs(z):.0e}", "| fewest values (found, proved)", Q.U.certified(v, v.on, (a,), 3))


def turned():
    v = Q.sol(); print("brackets of the pairs at the point", {k: f"{x:.0e}" for k, x in turn(v).items()}); print("values left", len(v.on), "charges", np.linalg.matrix_rank(v.X[v.on], tol=1e-7))
    o, f, sure, rows = Q.rbreak(v, v.on); print("terms outside the span, by order", o, "; order where the common weight breaks", f, "(searched to 60; proved", sure, ")")
    print("largest term of values alone: values, size", Q.big(v, (), 10), "; fewest values", Q.U.certified(v, v.on, (), 10))
    for a in (39, 40, 127, 258, 348): n, z = Q.big(v, (a,), 10); print("  linear in", v.lab(a), ": values", n, f"size {abs(z):.0e}", "fewest", Q.U.certified(v, v.on, (a,), 10))
    for a in (39, 40):
        R = sorted(((abs(z), n, v.lab(b)) for b in v.even for n, z in [Q.big(v, (a, b), 2)] if n is not None), reverse=True)[:4]; print("  mass terms of", v.lab(a), [(f"{z:.0e}", n, l) for z, n, l in R])


def induced():
    """the turned point with the two heavy fields 127 and 258 moved, as the terms of 12 values ask, to about 4e-7: does a constant appear, and how large?"""
    v = Q.sol(); turn(v); on, val = list(v.on), v.val; k = [abs(Q.big(v, (a,))[1]) for a in (137, 246, 366)]; X = max(k) / 0.1; print("terms of 12 values", [f"{x:.0e}" for x in k], "; size given to 127 and 258 (upper estimate)", f"{X:.0e}")
    v.on = [*on, 127, 258]; v.val = np.r_[val, X, X]; v.S = abs(v.val); o, f, sure, rows = Q.rbreak(v, v.on); print("new directions by order", o, "; common weight breaks at", f, "proved" if sure else "")
    print("largest closed term", Q.big(v, (), 20)); [print("  ", int(q[:-1].sum()), f"size {np.prod(v.S ** q[:-1]):.0e}", "with 127, 258:", q[-3:-1].astype(int).tolist()) for q in rows]


def group():
    """discrete charges that the point keeps: torsion of (charge lattice)/(charges of the values), with the class of each light kind"""
    from sympy import ZZ, Matrix
    from sympy.matrices.normalforms import smith_normal_form as snf
    pts = [("M68", Q.sol())]
    for n in ("su4", "su3"):
        q = __import__("json").loads(B.STORE.read_text())[n]; v = B.make(q["content"], q["hidden"]); B.setp(v, q["parity"]); v.on, v.t = q["fields"], q["top"]; v.lib = Q.G.coords(Q.G.lattice_basis(v.s.s.raw if hasattr(v.s, "s") else v.s.raw), v.m.raw); pts.append(("M65 " + n, v))
    for nm, v in pts:
        A = np.round(v.lib[v.on]).astype(int); d = snf(Matrix(A.tolist()), domain=ZZ); print(nm, "finite part of the charges kept", [abs(int(d[i, i])) for i in range(22) if abs(int(d[i, i])) > 1])


def brackets():
    v = Q.sol(); T = Q.shortest(v, 21); k = {i: s for s, p in PAIRS.items() for i in p}; c = collections.Counter()
    for n in T: q = collections.Counter({s: 0 for s in "abcd"}); [q.update({k[a]: int(m)}) for a, m in zip(v.on, n, strict=True) if a in k]; c[tuple(q[s] for s in "abcd")] += 1
    print("terms of order 21 by number of a, b, c, d: terms ; can be nonzero only if d = a + b + c"); [print("  ", z, n, "possible" if z[3] == sum(z[:3]) else "zero") for z, n in sorted(c.items())]


def triplets():
    v = Q.sol(); turn(v); A, Z = max(B.hsect(v).values(), key=lambda z: len(z[0])); T = [[Q.big(v, (a, b)) for b in Z] for a in A]; [print("   ", v.lab(a), [x[0] or 0 for x in r]) for a, r in zip(A, T, strict=True)]
    print("rank by generic terms", np.linalg.matrix_rank(np.array([[bool(x[0]) * r for x, r in zip(t, np.random.default_rng(i).uniform(1, 2, len(t)), strict=True)] for i, t in enumerate(T)])), "; five masses", [f"{x:.0e}" for x in Q.heavy5(v, T)[0]])


def dterm():
    v = Q.sol(); g = Q.G.scale(20); r = g[1] / MP; O = v.on; G = (v.X[O].T * (v.S * r) ** 2) @ v.X[O]; P = np.linalg.pinv(G, rcond=1e-9); qx = v.X[39]; s = 3 * v.X @ P @ qx    # K = sum |phi|^2: V = |F|^2 with F of charge -q_X; heavy gauge bosons integrated out
    print("shift of the scalar mass^2 over the gravitino's, by kind, over every odd state: least, median, most")
    for nm, w in B.KIND.items(): i = [a for a in range(v.n) if v.p[a] and (v.s.w[a] == v.o * np.array(w)).all()]; print("  ", nm, len(i), np.round([s[i].min(), np.median(s[i]), s[i].max()], 0))
    print("   least left norm^2 of a massless state (0 would be a neutral field)", round(float((v.X**2).sum(1).min()), 3)); print("   the Q, u and Higgs of the top", np.round(s[list(v.t)], 0), "; the lifter itself", round(float(s[39])))


def m65():
    for name in ("su4", "su3"):
        os.environ["POINT"] = name; q = __import__("json").loads(B.STORE.read_text()).get(name)
        if not q: continue
        v = B.make(q["content"], q["hidden"]); B.setp(v, q["parity"]); v.on, v.x = q["fields"], np.sqrt(np.clip(q["size"], 1e-12, None) / max(q["size"])); on = v.on; print(name, "content", q["content"], "hidden", q["hidden"], "fields on", len(on), "even", len(v.even)); rt = {tuple((np.round(z, 4) + 0.0).tolist()) for z in v.f.roots}
        print("   pairs of values that differ by a broken root", [(v.lab(a), v.lab(b)) for a in on for b in on if a < b and v.m.copy[a][1] == v.m.copy[b][1] and tuple((np.round(v.X[a] - v.X[b], 4) + 0.0).tolist()) in rt and not any({a, b} <= set(j) for j in v.joins)])
        if getattr(v, "lib", None) is None: v.lib = Q.G.coords(Q.G.lattice_basis(v.s.s.raw if hasattr(v.s, "s") else v.s.raw), v.m.raw)
        v.S = v.x * 0.37; v.val = v.S + 0j; o, f, sure, _ = Q.rbreak(v, on); print("   closed terms of values alone, new directions by order", o, "; common weight breaks at", f, "proved" if sure else "")
        L = []
        for a in v.even:
            if a in on: continue
            n = Q.U.certified(v, on, (a,), 3); m = min([z[0] for b in v.even for z in [Q.U.certified(v, on, (a, b), 2)] if isinstance(z[0], int)] or [99]); L.append((n, m, v.lab(a)))
        print("   fields off: (fewest values of the linear term (found, proved), fewest values of a mass term): fields", collections.Counter(z[:2] for z in L).most_common(30))


def parities():
    want = {"matter": "QudLe", "baryon": "Qud", "lepton": "Le"}
    for name, v in (("M68", Q.m68()), ("M65 SU(4)", B.make(23, 4))):
        if not hasattr(v, "PD"): v.PD, v.an, v.t0, v.rk = v.X, np.zeros(v.n), 0.0, getattr(v, "rk", set())   # no anomalous U(1)
        h_ = np.array([0], dtype=np.int64)
        for q in v.ns: h_ = np.concatenate([h_, h_ ^ q])
        s = v.s if hasattr(v.s, "w") else v; W = v.w if hasattr(v, "w") else s.w; sg = {k: (W == v.o * np.array(z)).all(1).astype(int) - (W == -v.o * np.array(z)).all(1) for k, z in B.KIND.items()}
        for p_, odd in want.items():
            n = [0, 0, 0]; tops = B.tops
            for h in h_.tolist():
                p = Q.G.par(v.bits & h)[v.m.fa]
                if any((g * p).sum() != (3 if k in odd else 0) or (g * (1 - p)).sum() != (0 if k in odd else 3) for k, g in sg.items()): continue
                n[0] += 1
                if p_ == "matter": continue
                B.setp(v, h); E = Q.flat(v, v.even); jo = {bool(v.w1[j[0], :2].any()) for j in v.joins if set(j) <= set(E)}
                if len(jo) < 2: continue
                n[1] += 1; sel = Q.G.sel; Q.G.sel = lambda v_, z, par, sel=sel, odd=odd: sel(v_, z, int("Q" in odd))
                try: n[2] += any(len(Q.under(v, t)[1]) == 2 for t in tops(v)[:400])
                except Exception as e: n[2] = repr(e)[:60]
                finally: Q.G.sel = sel
            print(name, p_, "parity: elements with three families on the right side", n[0], "of", len(h_), "" if p_ == "matter" else f"; both joins with D = 0 {n[1]}; and a top {n[2]}", flush=True)


if __name__ == "__main__":
    for c in sys.argv[1:]: print("==", c, flush=True); globals()[c]()
