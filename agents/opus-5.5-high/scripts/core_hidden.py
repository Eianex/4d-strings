# ruff: noqa: E501, E741
r"""core-hidden: can the own hidden forces of M56 make the dilaton break supersymmetry at zero energy?  (report core-hidden.md, R12700 to R12719)

octets : masses of the three octets of SO(8) at the 28-value point, engine of core_check70 (rules of zeros, one drawn coefficient per invariant), and the reduction P of the condensate
third  : the entries of that mass matrix that vanish, to 30 values
high   : the same entries with the rules of zeros at 11 and 12 values, and the mass of the third octet
exact  : exact test of the terms with 8 and 11 values
second : every other simple hidden force kept whole, or an SU(2) inside SU(3), with the even neutral fields of the point: is D = 0 possible by charges?  (linear programme, whole Cartan)
scale  : strong scale, gravitino on the slope and at the minimum made by a constant, and the energy left, for 1/alpha 17.5 to 25
share  : K = -ln(S + S*) + |f|^2, any W(S, f): mean mass^2 of the field that breaks supersymmetry at V = V' = 0, against the share of the dilaton
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> CORE_TMP=<scratch> python core_hidden.py <command>
"""
import sys

import numpy as np


def so8(R, prod):
    """the 24 roots of SO(8) among the hidden roots: the connected part with 24 roots"""
    A, left, out = np.abs(prod(R, R)) > 1e-6, set(range(len(R))), []
    while left:
        c, new = set(), {left.pop()}
        while new:
            c |= new
            new = {j for i in new for j in np.flatnonzero(A[i])} - c
        left -= c
        out.append(sorted(c))
    return R[next(c for c in out if len(c) == 24)]


def octets(draws="6"):
    import core_check70 as C
    R = so8(C.ROOTS, lambda a, b: a @ C.G @ b.T)
    w = np.round(C.P @ C.G @ R.T).astype(int)
    ch = np.flatnonzero(np.abs(w).any(1))
    a0 = ch[0]
    A, B = [int(i) for i in ch if (w[i] == w[a0]).all()], [int(i) for i in ch if (w[i] == -w[a0]).all()]
    print("charged components", len(ch), "| one weight and its opposite:", [C.name(i) for i in A], [C.name(i) for i in B])
    B = [next(b for b in B if (C.P[b] - C.P[a] == C.P[B[0]] - C.P[A[0]]).all() or (C.K[b] == C.K[a] and C.SG[b] == C.SG[a])) for a in A]
    v, M = C.point_values(), C.Mono(C.ON, 5)
    for i, j in ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)):
        o = {}
        for n in range(1, 11):
            y, z = C.live((A[i], B[j]), n, M, v)
            if y or z:
                o[n] = (len(y), len(z), [C.name(k) for k in y[0][0]] if y else "all cancel")
                if y:
                    break
        print("  octets", i, j, "| first order: families of terms that stay, that cancel, example:", o or "none up to 10 values", flush=True)
    for x in (17.5, 20., 25.):
        f, u = C.sizes(x)
        g, r = (4 * np.pi / x)**.5, []
        for q in range(int(draws)):
            C.SEED = q
            C.tensor.cache_clear()
            m = C.matrix(A, B, range(1, 11), v, M=M)
            m = sum(y * f**n for n, y in m.items())
            t = np.linalg.svd(np.triu(m) + np.triu(m, 1).T)[1] * u                           # one coefficient for each pair of octets
            r.append([t[0], t[1], t[2] / t[0], (t[0] * t[1] / (5.27e17 * g)**2)**.2])
        print("1/alpha", x, "| two masses in GeV, third / first, P = (m1 m2 / M_s^2)^(1/5), median of the draws", [f"{y:.1e}" for y in np.median(r, 0)], "| P from", f"{min(y[3] for y in r):.2f} to {max(y[3] for y in r):.2f}", flush=True)


def high(lo="11", hi="12", draws="4"):
    """mass of the third octet from terms with 11 or 12 values, rules of zeros and parallel doublets included; P = (m1 m2 m3 / M_s^3)^(1/6)"""
    import core_check70 as C
    A, B, v, M = [29, 142, 143], [30, 144, 145], C.point_values(), C.Mono(C.ON, 6)
    N = [8, *range(int(lo), int(hi) + 1)]
    for i, j in ((0, 0), (1, 1), (1, 2), (2, 2)):
        for n in N[1:]:
            ok, why = C.allowed((A[i], B[j]), M((A[i], B[j]), n))
            y = [C.value((A[i], B[j]), fam, v) for fam in C.families((A[i], B[j]), ok)]
            print("  octets", i, j, "values", n, dict(why), "| families", len(y), "that cancel at the point", sum(abs(a) < 1e-9 * b for a, b in y), "largest", f"{max((abs(a) for a, _ in y), default=0):.1e}", flush=True)
    r = {17.5: [], 25.: []}
    for q in range(int(draws)):
        C.SEED = q
        C.tensor.cache_clear()
        m = C.matrix(A, B, N, v, M=M)
        for x in r:
            f, u = C.sizes(x)
            t = sum(y * f**n for n, y in m.items())
            t = np.linalg.svd(np.triu(t) + np.triu(t, 1).T)[1] * u
            r[x].append([*t, (np.prod(t) / (5.27e17 * (4 * np.pi / x)**.5)**3)**(1 / 6)])
    for x, t in r.items():
        print("1/alpha", x, "| three masses in GeV and P, median", [f"{y:.1e}" for y in np.median(t, 0)], "| P from", f"{min(y[3] for y in t):.1e} to {max(y[3] for y in t):.1e}", flush=True)


def exact(which="01,11,12,22", limit="4e6"):
    """the terms of 8 (01) and 11 values with the exact operators of core_check70_zero: do they vanish?"""
    import core_check70 as C
    import core_check70_zero as Z
    A, B, M = [29, 142, 143], [30, 144, 145], C.Mono(C.ON, 6)
    rng = np.random.default_rng(1)
    for w in which.split(","):
        i, j = map(int, w)
        for m in C.allowed((A[i], B[j]), M((A[i], B[j]), 8 if w == "01" else 11))[0]:
            f, out = [A[i], B[j], *m], []
            n = {k: len(Z.opts(k, "0")) for k in f}
            big = sorted(f, key=lambda k: -n[k])
            cost = float(np.prod([float(n[k]) for k in big[3:]]))
            for _ in range(3):                                                               # the three dearest fields stand where nothing is summed
                g = [*rng.permutation(big[:3]), *rng.permutation(big[3:])]
                out.append(Z.zero(tuple(int(k) for k in g), float(limit)))
            print("  octets", w, [C.name(k) for k in m], "| choices", f"{cost:.0f}", "| vanishes (True, False, None = too many):", out, flush=True)


def third(which="00,11,12,22", limit="12", top="30"):
    """the entries that vanish to ten values, to `top` values: integer programme with charges, right momenta and planes (necessary rule), and charges alone at every order"""
    from core_hidden56 import in_cone, largest, m56
    from core_hidden56 import octets as eight
    from core_push import data
    from guarded_build_sets import Fields
    D, M = data(), m56()
    S, on, F = Fields(M, D.o), sorted(D.z), eight(M)
    sz = {f: .317 * (4 * np.pi / 20)**.5 * abs(v) for f, v in D.z.items()}
    print("octets", F, "sectors", [int(M.K[a]) for a, _ in F], flush=True)
    for i, j in (map(int, w) for w in which.split(",")):
        q = M.P[F[i][0]] + M.P[F[j][1]]
        z = largest(S, (F[i][0], F[j][1]), on, sz, top=int(top), limit=float(limit)) if in_cone(M.P[on], q) else "charges never allow it"
        print("  octets", i, j, "| largest term up to", top, "values:", (f"{z[0]:.1e}", sum(z[1].values()), z[1]) if isinstance(z, tuple) else z, flush=True)


def second():
    from core_push import data
    from scipy.optimize import linprog
    D = data()
    al = {f"{n}:{i}": s for i, (n, s) in enumerate(D.al)}
    S, A = np.vstack([s for _, s in D.al]), D.P.sum(0)
    z = np.array(sorted(D.z))
    ours = [k for k in al if np.abs(D.P[z] @ al[k].T).max() < 1e-6 and not k.startswith("D4")]
    # colour, weak force and hypercharge: the point is neutral under them; hypercharge is a combination that all values miss
    U = np.linalg.svd(D.P[z], full_matrices=True)
    null = U[2][np.sum(U[1] > 1e-7):]
    print("simple factors", list(al), "| untouched by the 28 values", ours, "| rank of the values", int(np.sum(U[1] > 1e-7)))
    vis = np.vstack([al[k] for k in ours])
    from core_hidden56 import m56
    Y = m56().Y
    E = np.flatnonzero(~D.o & (np.abs(D.P @ vis.T).max(1) < 1e-6) & (np.abs(D.P @ Y) < 1e-4))
    print("even neutral fields (every component)", len(E), "| the 28 values among them", set(z) <= set(E), "| dimension left alone by the values", len(null))

    def flat(keep):
        F = E[(np.abs(D.P[E] @ np.vstack(keep).T).max(1) < 1e-6)]
        if not len(F):
            return 0, False
        r = linprog(np.zeros(len(F)), A_eq=D.P[F].T, b_eq=-A / 12, bounds=(0, None))
        s = linprog(np.zeros(len(F)), A_eq=(D.P[F] @ S.T).T, b_eq=-S @ A / 12, bounds=(0, None))
        assert s.status in (0, 2)
        return len(F), r.status == 0

    d4 = next(k for k in al if k.startswith("D4"))
    print("SO(8) whole:", flat([al[d4]]))
    a2 = next(k for k in al if k.startswith("A2") and k not in ours)
    three = [*al[a2], al[a2].sum(0)] if len(al[a2]) == 2 else list(al[a2])
    for k in al:
        if k not in ours and k != d4:
            print(k, "whole, alone and with SO(8): fields that may be on, D = 0:", flat([al[k]]), flat([al[k], al[d4]]))
    for i, r in enumerate(three):
        print("SU(2) number", i, "inside", a2, "whole, alone and with SO(8):", flat([r[None]]), flat([r[None], al[d4]]))


def scale():
    """C = 6: three heavy octets; C = 5: two heavy ones with P of `octets`, P below 1 at C = 6 from `high`; at C = 5 the value of the third taken as one string unit"""
    from core_hidden56 import m32
    dark = 2.3e-12**4                                                                        # measured vacuum energy in GeV^4
    for C, x, p in [(6, 17.5, 1.), (6, 20., 1.), (6, 25., 1.), (6, 17.5, .077), (6, 20., .055), (6, 25., .034), (5, 17.5, .17), (5, 20., .13), (5, 25., .089)]:
        g, a = (4 * np.pi / x)**.5, 4 * np.pi * x / C                                        # a = 2 Re S x (exponent of the condensate)
        m, lo = m32(x, C, p), m32(x, C, p, False)
        print(f"C {C} 1/alpha {x} P {p}: strong scale {5.27e17 * g * (p * np.exp(-2 * np.pi * x / C))**(1 / 3):.1e} GeV | gravitino: slope {lo:.1e}, with a constant {m:.1e} GeV | energy on the slope {(1 + a)**2 - 3:.0f} (gravitino M_P)^2, with a constant -3 | decimals to cancel against the measured energy {np.log10(3 * (m * 2.4e18)**2 / dark):.0f}")
    print("one SU(2) (M60), C = 2, P = 1:", {x: f"{m32(x, 2, 1., False):.0e} to {m32(x, 2):.0e} GeV" for x in (8, 12, 16)})


def share():
    """f = share of |F|^2 carried by S.  Expected: mean mass^2 / gravitino^2 = 2 - 6 f^2"""
    import sympy as sp
    s, t, q, p = sp.symbols("s t q p")
    rng = np.random.default_rng(0)
    H = sp.Rational(1, 2)
    for f in (1, sp.Rational(9, 10), sp.Rational(7, 10), 1 / sp.sqrt(3), H, 0):
        Fs, Fq = sp.sqrt(3 * f), sp.sqrt(3 * (1 - f))                                       # D_a W in a unit frame, W = 1, S + S* = 1, second field at 0
        out = []
        for _ in range(2):                                                                   # the free second and third derivatives do not matter
            c = [sp.Rational(int(k), 7) for k in rng.integers(-9, 9, 4)]
            a, b, k = sp.symbols("a b k")
            wsq = c[0] if Fs != 0 and Fq != 0 else k                                       # at the two ends the slopes fix the mixed derivative
            W = lambda x, y, a=a, b=b, wsq=wsq, c=c, Fs=Fs, Fq=Fq: 1 + (Fs + 1) * (x - H) + Fq * y + a * (x - H)**2 / 2 + wsq * (x - H) * y + b * y**2 / 2 + c[1] * (x - H)**3 + c[2] * (x - H)**2 * y + c[3] * y**3          # noqa: E731
            r = s + t
            A, B = W(s, q), W(t, p)
            K = q * p - sp.log(r)
            V = sp.exp(K) * ((r * sp.diff(A, s) - A) * (r * sp.diff(B, t) - B) + (sp.diff(A, q) + p * A) * (sp.diff(B, p) + q * B) - 3 * A * B)
            at = {s: H, t: H, q: 0, p: 0}
            assert sp.simplify(V.subs(at)) == 0
            e = [sp.expand(sp.diff(V, z).subs(at)) for z in (s, q)]
            sol = sp.solve(e, [a, b] if wsq != k else [a, k] if Fq == 0 else [k, b], dict=True)
            m = [[sp.diff(V, z, y).subs(at).subs(sol[0]).subs({a: 1, b: 1}) for y in (t, p)] for z in (s, q)]
            n = [Fs / sp.sqrt(3), Fq / sp.sqrt(3)]
            out.append(round(float(sp.re(sp.N(sum(n[i] * n[j] * m[i][j] for i in range(2) for j in range(2))))), 9))
        print("share of the dilaton", round(float(f), 4), "| mean mass^2 / gravitino^2", out, "| 2 - 6 f^2 =", round(float(2 - 6 * f**2), 9))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
