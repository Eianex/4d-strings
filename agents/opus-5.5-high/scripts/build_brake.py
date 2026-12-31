# ruff: noqa: B023, E501, E701, E702, E731, E741
r"""build-brake: one hidden force plus a constant, lifted to zero energy: what it predicts for the superpartners (report build-brake.md)

W = W0 + X + f Z,  X = B phi1^n1 phi2^n2 exp(-a S),  K = -ln(S + S*) + |phi|^2 + |Z|^2 - |Z|^4 / L^2,  Planck units.
A = 2 a s;  n = n1 + n2;  m = gravitino.  An anomalous U(1) with charges q and shift d of S, a d = n.q, is kept with its D term (stiffness k >> 1).
hand    : masses at the supersymmetric point against the closed formula
lift    : the full minimum after the lift: shift of S and of the sizes, masses, gaugino, D term
limits  : how much lift the brake stands; barrier; lift that falls with S as another hidden force would
rebate  : sizes that the brake itself gives to the hidden masses
line    : gravitino, constant and gauginos against 1/alpha, by hidden group
higgs   : mu asked by the light Higgs with the measured 125 GeV (tan b of build-topbottom), one loop
tests   : inflation, late decays, stable partner
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python build_brake.py <command>|all
"""
import json
import sys

import mpmath as mp
import numpy as np
import sympy as sy
from scipy.optimize import brentq

MP, MS1 = 2.435e18, 5.27e17
GROUPS = {"SU(3)": 3, "SU(4)": 4, "SU(5)": 5, "SU(6)": 6, "SO(8)": 6, "E6": 12}
mp.mp.dps = 50


class Model:
    """fields s t r1 h1 r2 h2 zr zi (S = s + i t, phi = r exp(i h), Z = zr + i zi)"""

    def __init__(m, As, n, q, L=0.1, k=10**12, explicit=None, charge=0):
        m.n, m.q, m.a, m.k = [mp.mpf(z) for z in n], [mp.mpf(z) for z in q], mp.mpf(8) * mp.pi**2 / 4, k
        m.s0 = mp.mpf(As) / m.a; m.A = 2 * m.a * m.s0; m.d = sum(x * y for x, y in zip(m.n, m.q, strict=True)) / m.a
        m.r0 = [mp.sqrt(x / m.A) for x in m.n]
        # W0 = 1; X = -1 / (1 + A) at the supersymmetric point
        m.B = -1 / (1 + m.A) / (m.r0[0] ** m.n[0] * m.r0[1] ** m.n[1] * mp.exp(-m.a * m.s0))
        v = m.v = sy.symbols("s t r1 h1 r2 h2 zr zi", real=True); f = m.f = sy.Symbol("f", real=True); s, t, r1, h1, r2, h2, x, y = v
        N, Q, a, B, d = [sy.Float(str(z), 50) for z in m.n], [sy.Float(str(z), 50) for z in m.q], sy.Float(str(m.a), 50), sy.Float(str(m.B), 50), sy.Float(str(m.d), 50)
        mod, ph = B * sy.exp(N[0] * sy.log(r1) + N[1] * sy.log(r2) - a * s), N[0] * h1 + N[1] * h2 - a * t
        X = (mod * sy.cos(ph), mod * sy.sin(ph)); lin = 0 if explicit else 1; fv = f; ce = [sy.Rational(charge) * z / sum(N) for z in N]; f = f * sy.exp(sum(c * sy.log(z / sy.Float(str(z0), 50)) for c, z, z0 in zip(ce, (r1, r2), m.r0, strict=True)))   # f holds (phi1^n1 phi2^n2)^(charge / n), phase left out: with q = (1, 1) Z has charge -charge
        W = (1 + X[0] + lin * f * x, X[1] + lin * f * y); sq = lambda c, e: (c * X[0] + e * W[0]) ** 2 + (c * X[1] + e * W[1]) ** 2
        u = x**2 + y**2; L2 = sy.Float(str(L), 50) ** 2; kz, kzz = 1 - 2 * u / L2, 1 - 4 * u / L2   # K_Z = kz Z*, K_ZZ*
        Dz = (lin * f + kz * (x * W[0] + y * W[1])) ** 2 + (kz * (x * W[1] - y * W[0])) ** 2
        eK = sy.exp(r1**2 + r2**2 + u - u**2 / L2) / (2 * s)
        m.D = -charge * lin * Q[0] * u + Q[0] * r1**2 + Q[1] * r2**2 - d / (2 * s)
        VF = eK * (sq(-2 * a * s, -1) + ((N[0] * X[0] + ce[0] * lin * f * x + r1**2 * W[0]) ** 2 + (N[0] * X[1] + ce[0] * lin * f * y + r1**2 * W[1]) ** 2) / r1**2 + ((N[1] * X[0] + ce[1] * lin * f * x + r2**2 * W[0]) ** 2 + (N[1] * X[1] + ce[1] * lin * f * y + r2**2 * W[1]) ** 2) / r2**2 + Dz / kzz - 3 * (W[0] ** 2 + W[1] ** 2))
        if explicit: VF = VF + f**2 / (2 * s) ** explicit + u
        kk = sy.Symbol("kk"); m.V = VF + kk * m.D**2 / (2 * s); m.g32 = eK * (W[0] ** 2 + W[1] ** 2)
        m.FS = sy.sqrt(eK) * (-2 * a * s * X[0] - W[0])    # F^S / (2 s) up to the sign: tree gaugino mass
        allv = (*v, fv, kk); m.grad = [sy.diff(m.V, z) for z in v]; lam = lambda e: (lambda fun: lambda *z: fun(*z, m.k))(sy.lambdify(allv, e, "mpmath", cse=True))
        m.fV, m.fg, m.fm, m.fF, m.fD = lam(m.V), lam(m.grad), lam(m.g32), lam(m.FS), lam(m.D)
        m.fH = lam([[sy.diff(g, z) for z in v] for g in m.grad]); m.L, m.lin, m.ex = L, lin, explicit

    def masses(m, p, f):
        s, _, r1, _, r2, _, x, y = p; kzz = 1 - 4 * (x * x + y * y) / m.L**2
        G = [1 / (2 * s * s), 1 / (2 * s * s), 2, 2 * r1**2, 2, 2 * r2**2, 2 * kzz, 2 * kzz]
        H = mp.matrix(m.fH(*p, f)); M = mp.matrix(8, 8)
        for i in range(8):
            for j in range(8): M[i, j] = H[i, j] / mp.sqrt(G[i] * G[j])
        return sorted(mp.eigsy(M, eigvals_only=True))

    def susy(m): return [m.s0, 0, m.r0[0], 0, m.r0[1], 0, 0, 0]

    def lifted(m):
        """real minimum with V = 0: unknown s r1 r2 zr f"""
        f0 = mp.sqrt(3) * m.A / (1 + m.A) * (mp.sqrt((2 * m.s0) ** (m.ex - 1) * mp.exp(m.r0[0] ** 2 + m.r0[1] ** 2)) if m.ex else 1); z0 = m.L**2 / (2 * mp.sqrt(3)) * m.lin
        full = lambda s, r1, r2, z: (s, mp.mpf(0), r1, mp.mpf(0), r2, mp.mpf(0), z, mp.mpf(0))
        def eq(s, r1, r2, z, f):
            p = full(s, r1, r2, z); g = m.fg(*p, f); return [g[0], g[2], g[4], g[6], m.fV(*p, f)]
        w, K = (m.s0, m.r0[0], m.r0[1], z0, f0), m.k
        for m.k in (10**4, 10**8, K): w = tuple(mp.findroot(eq, w, tol=1e-20, maxsteps=60))   # stiffen the D term by steps
        return full(*w[:4]), w[4]


def hand(out):
    print("masses^2 of the scalars at the supersymmetric point, in units of the gravitino; Z decoupled; formula M = A + n + n/A, M^2 -+ M - 2; loose size -2, its phase 0; gauge -> 0 and stiffness")
    for As, n, q in ((15.7, (1, 2), (1, 1)), (15.7, (3, 6), (1, 1)), (11, (0.5, 0.25), (2, -1)), (19.6, (1, 1), (1, 3))):
        m = Model(As, n, q); e = [z / m.fm(*m.susy(), 0) for z in m.masses(m.susy(), 0)]; N = sum(m.n); M = m.A + N + N / m.A
        r = {"A": float(m.A), "n": n, "q": q, "gradient": float(max(abs(z) for z in m.fg(*m.susy(), 0))), "masses^2": [float(z) for z in e], "formula": [float(M * M - M - 2), float(M * M + M - 2)], "dilaton mass / m": float(M)}
        out.append(r); print(json.dumps(r, default=float))


def lift(out):
    print("after the lift, V = 0.  F term of Z (exact e^K) or explicit f^2 / (2 s)^p")
    for As, n, q, ex, ch in ((15.7, (1, 2), (1, 1), None, 0), (15.7, (3, 6), (1, 1), None, 0), (11, (1, 2), (1, 1), None, 0), (19.6, (1, 2), (1, 1), None, 0), (15.7, (1, 2), (1, 4), None, 0), (15.7, (1, 2), (1, 1), 2, 0), (15.7, (1, 2), (1, 1), None, 1)):
        m = Model(As, n, q, explicit=ex, charge=ch); nq = sum(a * b for a, b in zip(m.n, m.q, strict=True)); de = sum(a * b * b for a, b in zip(m.n, m.q, strict=True)) + nq**2 / m.A; p, f = m.lifted(); g = m.fm(*p, f); N = sum(m.n)
        e = [z / g for z in m.masses(p, f)]; gau = abs(m.fF(*p, f)) / mp.sqrt(g)
        r = {"A": float(m.A), "n": n, "q": q, "lift": f"1/(2s)^{ex}" if ex else f"field Z of charge {-ch * q[0]}", "shift of s": float(p[0] / m.s0 - 1), "shift of sizes": [float(p[2] / m.r0[0] - 1), float(p[4] / m.r0[1] - 1)], "Z": float(p[6]), "f / |W0|": float(f), "gradient": float(max(abs(z) for z in m.fg(*p, f))), "masses^2 / m^2": "not computed" if ch else [float(z) for z in e], "gaugino / m": float(gau), "3 / (A + n)": float(3 / (m.A + N)), "D term, mass^2 per unit charge / m^2": float(m.k * m.fD(*p, f) / p[0] / g), "formula": float(3 * (ex or 0) * nq / de - 3 * m.A * ch * m.q[0] / de)}
        out.append(r); print(json.dumps(r))


# ---- S alone, Z integrated out: V in units of m^2 MP^2, y = s / s0, W0 = 1
Y = np.linspace(0.8, 6.0, 26001)


def minima(v): return np.nonzero((v[1:-1] < v[:-2]) & (v[1:-1] < v[2:]))[0] + 1


def follow(VF, U, top=20.0, step=0.01):
    """raise r in VF + r U and follow the minimum that is the supersymmetric one at r = 0 (a later, deeper one far out is another vacuum).  Returns r and place where it reaches V = 0, and the last r and height before it disappears"""
    i, zero, last = np.argmin(abs(Y - 1)), None, None
    for r in np.arange(0, top, step):
        v = VF + r * U; c = minima(v); c = c[abs(Y[c] - Y[i]) < 0.02]
        if not len(c): break
        i = c[np.argmin(abs(c - i))]; last = (r, v[i])
        if zero is None and v[i] >= 0: zero = (r, i, v[i:].max(), Y[i + np.argmax(v[i:])])
    return zero, last


def limits(out):
    for As in (11.0, 15.7, 19.6, 25.0):
        A0 = 2 * As; w = A0 / (1 + A0); X = -np.exp(-A0 / 2 * (Y - 1)) / (1 + A0); W = 1 + X
        VF, up = ((-A0 * Y * X - W) ** 2 - 3 * W**2) / Y / w**2, lambda c, p: 3 * np.exp(-c * (Y - 1)) / Y**p   # noqa: B023
        gau = (abs(-A0 * Y * X - W) / W)
        z, _ = follow(VF, up(0, 1), step=0.001); row = {"a s": As, "field Z, exp(K)": {"lift / 3 m^2": z[0], "s shift": Y[z[1]] - 1, "gaugino / m": gau[z[1]], "barrier / (m^2 MP^2)": z[2], "barrier at s / s0": z[3]}}
        V0 = VF + z[0] * up(0, 1); e = {p: follow(V0, up(0, p) / 3)[1][0] for p in (1, 2)}
        row["largest extra energy / (m^2 MP^2), falling as s^-p"] = e; row["largest H / m"] = {p: float(np.sqrt(v / 3)) for p, v in e.items()}
        reach = lambda c, p: follow(VF, up(c, p), top=3)[0]
        def edge(g, a, b):
            for _ in range(9): m = (a + b) / 2; a, b = (m, b) if g(m) else (a, m)
            return round(a, 2)
        row["steepest lift that reaches zero"] = {"s^-p, p": edge(lambda p: reach(0, p), 1, 20), "exp(-c s / s0) / s, c": edge(lambda c: reach(c, 1), 0, 20)}
        out.append(row); print(json.dumps(row, default=float), flush=True)


# ---- numbers
def point(x, C, copies=2, P=1.0, pref=1.0, n=0.0):
    """x = 1/alpha of ours; copies = level: the hidden level-one 1/alpha is x / copies.  Returns gravitino (GeV), |W0| in string units, A, M_s"""
    s = x / copies / 4 / np.pi; a_s = 2 * np.pi * x / copies / C; M = MS1 / np.sqrt(s); W = M**3 / MP**2 * P * pref * np.exp(-a_s)
    return W * 2 * a_s / np.sqrt(2 * s), P * pref * (1 + 2 * a_s) * np.exp(-a_s), 2 * a_s, M


def rebate(out):
    k = np.sqrt(MP**2 / MS1**2 / 16 / np.pi**2); print(f"size of a value that feeds hidden matter of index T, in string units: {k:.3f} sqrt(T), whatever C and 1/alpha (no other term in W on it)")
    r = {"unit": k}
    for C in (3, 4, 5, 6, 12):
        one = {T: float((k * np.sqrt(T)) ** (T / C)) for T in (1, 2, 3, 6, 8)}
        r[f"C {C}"] = {"P of one value feeding index T": one, "insertions (T times order, one value each) for P 1e-1 .. 1e-6": [round(C * j * np.log(10) / -np.log(k), 1) for j in (1, 2, 3, 6)]}
        print(C, json.dumps(r[f"C {C}"]))
    out.append(r)


def amsb(x):  # b g^2 / 16 pi^2 at the string for the three gauginos, minimal content
    return [b / (4 * np.pi * x) for b in (33 / 5, 1, -3)]


def line(out):
    print("gravitino GeV / |W0| string units / values of 0.37 in it; P = 1, prefactor 1")
    for copies in (2, 1):
        for g, C in GROUPS.items():
            row = {}
            for x in (14, 17, 20, 23, 25, 30, 34):
                m, w, A, _ = point(x, C, copies); row[x] = [float(f"{m:.1e}"), float(f"{w:.1e}"), round(np.log(w) / np.log(0.37), 1)]
            win = {}
            for t in (1e6, 1e7, 1e8):
                f = lambda x, t=t, C=C, copies=copies: np.log(point(x, C, copies)[0] / t); x = brentq(f, 6 * copies * C / 12, 200 * copies); w = point(x, C, copies)[1]
                win[f"{t:.0e}"] = {"x": round(x, 1), "x for a factor 10 either way": [round(brentq(lambda z, t=t, C=C, copies=copies: np.log(point(z, C, copies)[0] / t), 3 * copies * C / 12, 200 * copies), 1) for t in (10 * t, t / 10)], "|W0|": float(f"{w:.1e}"), "values of 0.37": round(np.log(w) / np.log(0.37), 1), "gaugino tree / m": round(3 / (point(x, C, copies)[2]), 3)}
            need = {x: [float(f"{t / point(x, C, copies)[0]:.0e}") for t in (1e6, 1e8)] for x in (14, 17, 20, 23, 25)}
            r = {"group": g, "level of ours": copies, "at x": row, "x that gives m": win, "P for m = 1e6, 1e8 at x": need}; out.append(r); print(json.dumps(r))
    print("one loop part of the gauginos / m at x = 20 (b = 33/5, 1, -3):", [round(z, 4) for z in amsb(20)])


def higgs(out):
    """one-loop MSSM soft masses, universal m0 = m at the string, gauginos c m, A = -c m, y_t of build-topbottom at the string; det = 0 of the Higgs matrix at m_S"""
    pi2 = 16 * np.pi**2; b = np.array([33 / 5, 1, -3])
    for ms, tb, g, yt in ((1e6, 1.4, 0.642, 0.908), (1e7, 1.2, 0.626, 0.886), (1e8, 1.1, 0.612, 0.865)):
        for c in (0.06, 0.1):
            M = MS1 * np.sqrt(2) * g; t = np.log(ms / M); N = 4000; h = t / N
            def rhs(z):  # g(3) yt At M(3) mQ mU mHu mHd mL mE mD
                G, y, A, m1, m2 = z[:3], z[3], z[4], z[5:8], z[8:]; S = 2 * y * y * (m2[0] + m2[1] + m2[2] + A * A); G2 = G * G; GM = G2 * m1 * m1
                return np.concatenate([b * G**3, [y * (6 * y * y - 16 / 3 * G2[2] - 3 * G2[1] - 13 / 15 * G2[0])], [12 * y * y * A + 32 / 3 * G2[2] * m1[2] + 6 * G2[1] * m1[1] + 26 / 15 * G2[0] * m1[0]], 2 * b * G2 * m1,
                                       [S - 32 / 3 * GM[2] - 6 * GM[1] - 2 / 15 * GM[0], 2 * S - 32 / 3 * GM[2] - 32 / 15 * GM[0], 3 * S - 6 * GM[1] - 6 / 5 * GM[0], -6 * GM[1] - 6 / 5 * GM[0], -6 * GM[1] - 6 / 5 * GM[0], -24 / 5 * GM[0], -32 / 3 * GM[2] - 8 / 15 * GM[0]]]) / pi2
            z = np.array([g, g, g, yt, -c, c, c, c, 1, 1, 1, 1, 1, 1, 1.0])
            for _ in range(N): k1 = rhs(z); k2 = rhs(z + h / 2 * k1); k3 = rhs(z + h / 2 * k2); k4 = rhs(z + h * k3); z = z + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            hu, hd = z[10], z[11]; mu = {w: (lambda q: round(float(np.sqrt(q)), 2) if q > 0 else "none")((hd - w * w * hu) / (w * w - 1)) for w in (tb - 0.05, tb, tb + 0.05, 2, 5)}
            r = {"m_S": ms, "gauginos at the string / m": c, "tan b for the Higgs": tb, "m_Q^2 m_U^2 m_Hu^2 m_Hd^2 / m^2": np.round(z[8:12], 3).tolist(), "gauginos at m_S / m": np.round(z[5:8], 3).tolist(), "mu / m by tan b": mu}
            out.append(r); print(json.dumps(r))


def tests(out):
    As = 2.1e-9; H = lambda r: np.pi * MP * np.sqrt(As * r / 2)
    for m in (1e6, 1e7, 1e8):
        t = lambda M, c=1 / (4 * np.pi): (90 / np.pi**2 / 80) ** 0.25 * np.sqrt(c * M**3 / MP**2 * MP)   # decay with Planck strength, g* = 80
        r = {"m": m, "largest tensor ratio with H = 2 m": float(2 * m / H(1)) ** 2, "T after decay GeV: field of mass m, dilaton of 35 m": [float(t(m)), float(t(35 * m))], "lightest gaugino, 0.03 to 0.1 m": [0.03 * m, 0.1 * m], "surplus if stable, best case wino 2.8 TeV, (M / 2.8 TeV)^2": [(0.03 * m / 2800) ** 2, (0.1 * m / 2800) ** 2]}
        out.append(r); print(json.dumps(r))
    x = {"H (GeV) for r = 1e-3, 1e-2": [H(1e-3), H(1e-2)], "mass that decays at 5 MeV, Planck strength": brentq(lambda M: (90 / np.pi**2 / 10.75) ** 0.25 * np.sqrt(M**3 / 4 / np.pi / MP) - 5e-3, 1e2, 1e8)}
    out.append(x); print(json.dumps(x))


COM = dict(hand=hand, lift=lift, limits=limits, rebate=rebate, line=line, higgs=higgs, tests=tests)
if __name__ == "__main__":
    res = {}
    for c in COM if sys.argv[1] == "all" else sys.argv[1:]:
        print("==", c); COM[c](res.setdefault(c, []))
    if sys.argv[1] == "all": json.dump(res, open("agents/opus-5.5-high/data/build_brake.json", "w"), indent=0, default=float)
