# ruff: noqa: E501, E741
r"""build-partner: graviton and dilaton between two slow pieces of ordinary matter (report build-partner.md)

Normalisation: L = (M_P^2/2)[R - 2 (d phi)^2] - V, tree level g = e^phi, M_s = 1/sqrt(alpha') = g M_P/2.
alpha_A = d ln m_A / d phi with m_A in Planck units; the potential is -G m m' (1 + alpha alpha' e^(-r/lambda)) / r.

couple        : proton, electron, titanium and platinum, step by step, for five cases
data          : MICROSCOPE, Cassini, and the least mass from the 2020 torsion balance curve
hold          : what the sign of the energy says about any resting point; the sizes a loop series would need
m64           : string 17 of build-onetop (label M64): free directions of the stored point, their pull on the proton
hidden [FILE] : the same string, points that keep a piece of the hidden SU(4)
m64 and hidden need build_onetop.py, build_planefam.py and data/build_onetop_17.json (branch build-planefam)
"""
import copy
import inspect
import json
import pathlib
import sys

import numpy as np

PI, MP, HBARC = np.pi, 2.435e18, 0.19733                                 # reduced Planck mass in GeV; eV x micrometre
ATOM = {"Ti": (47.87, 22), "Pt": (195.08, 78), "Fe": (55.85, 26), "O": (16., 8), "Si": (28.09, 14)}
ETA, DETA = -1.5e-15, np.hypot(2.3e-15, 1.5e-15)                         # arXiv:2209.15487
GAM, DGAM = 2.1e-5, 2.3e-5                                               # Cassini, quoted in arXiv:1403.7377
# lower edge of the region excluded by the 2020 balance, read from the vector figure of arXiv:2002.11761 (micrometres, log10 |alpha|), 95 %
CURVE = np.array([[50.04, -.38], [45.01, -.23], [40.01, -.06], [35.02, .16], [32.01, .32], [28.02, .57], [25.01, .81], [22.01, 1.09], [20.01, 1.32], [18.01, 1.59], [16.01, 1.92], [14, 2.32], [13.01, 2.55], [11.01, 3.13], [10.01, 3.49], [8.9, 3.96], [7.9, 4.48], [7.1, 4.98], [6.3, 5.59]])


def charges(A, Z):
    """dilaton charges of an atom, eqs. for Q in arXiv:1007.2792 (F_A = 1): light quark mass, down - up, electron, electric"""
    a, c = (A - 2 * Z) / A, Z * (Z - 1) / A**(4 / 3)
    return np.array([.093 - .036 / A**(1 / 3) - .020 * a * a - 1.4e-4 * c, .0017 * a, 5.5e-4 * Z / A, (-1.4 + 8.2 * Z / A + 7.7 * c) * 1e-4])


def x3_plain():
    """1/alpha_3 at the string scale with only the known particles (one loop), level one"""
    x = 40.
    for _ in range(100):
        x = 1 / .118 + 7 / (2 * PI) * np.log(np.sqrt(4 * PI / x) * MP / 2 / 91.19)
    return x


def case(X3, ratio, n, ev, eS=None):
    """X3 = 1/alpha_3(M_s); ratio = (k_Y + k_2)/k_3; masses of matter carry n values, each proportional to g M_P; ev, eS: d ln / d ln g of the Higgs value and of the partners' mass"""
    m = ev + 1 + n                                                       # charged lepton or quark: value of the Higgs x g x n values
    b = 7 if eS is None else 3
    q = m - 8 / b                                                        # quark mass at the colour scale: m ~ alpha_3(M_s)^(-4/b)
    dg = 1 + (4 * PI * X3 + 3 * (2 / 3) * (m - 1) + (0 if eS is None else 4 * (eS - 1))) / 9
    # electric force at rest: thresholds b_i / 2 pi, b_i = 4/3 x charge^2 x colours; u, d, s stop at the colour scale; W: -7
    thr = 4 / 3 * (3 + 4 / 3 * 2 + 1 / 3) * (1 - m) + 4 / 3 * (4 / 3 + 2 / 3) * (1 - dg) - 7 * (1 - ev) + (0 if eS is None else 25 / 3 * (1 - eS))
    de = -(1 / 137.036) * (-2 * ratio * X3 + thr / (2 * PI))
    d = np.array([q - dg, q - dg, m - dg, de])
    at = {k: float(dg + charges(*v) @ d) for k, v in ATOM.items()}
    p = dg + .048 * (q - dg) - .5 * .0033 * (q - dg) + de * .63 / 938.3  # nucleon terms of the same paper
    earth = .32 * at["Fe"] + .68 * (at["O"] + at["Si"]) / 2
    return {"proton": float(p), "electron": m, "Ti": at["Ti"], "Pt": at["Pt"], "earth": earth, "dg": float(dg), "de": float(de), "ratio": float((p - m) / de)}


def cases():
    x = x3_plain()
    c6 = lambda X: 4 * PI * X / 6 + 1                                    # noqa: E731  gravitino ~ exp(-2 pi x / C), C = 6 (SO(8) of M56)
    return {
        f"only known particles below the string scale, 1/a3 = {x:.1f}": case(x, 8 / 3, 0, 1),
        "M56, 1/a3 = 19.5, partners follow the string scale": case(19.5, 8 / 3, 0, 1, 1),
        "M56, 1/a3 = 25,   partners follow the string scale": case(25, 8 / 3, 0, 1, 1),
        "M56, 1/a3 = 19.5, partners and Higgs value follow SO(8)": case(19.5, 8 / 3, 0, c6(19.5), c6(19.5)),
        "M64, 1/a3 = 24,   partners follow the string scale": case(24, 8 / 3, 0, 1, 1),
        "M56, 1/a3 = 19.5, three values in the electron mass": case(19.5, 8 / 3, 3, 1, 1),
    }


def couple():
    for k, c in cases().items():
        print(k)
        print(f"    proton {c['proton']:.1f}  electron {c['electron']:.1f}  Ti {c['Ti']:.3f}  Pt {c['Pt']:.3f}  Ti - Pt {c['Ti'] - c['Pt']:+.4f} ; force between protons / gravity {c['proton']**2:.0f} ; d ln Lambda {c['dg']:.1f}, d ln alpha_em {c['de']:.2f} ; d ln(m_p/m_e) / d ln alpha_em {c['ratio']:.0f}")
    print("charges Ti - Pt (light quark mass, down - up, electron, electric):", charges(*ATOM["Ti"]) - charges(*ATOM["Pt"]))


def least(a2):
    """shortest excluded range (micrometres) and least mass (meV) for a strength a2"""
    lam = np.interp(np.log10(a2), CURVE[:, 1], CURVE[:, 0])
    return float(lam), float(1e3 * HBARC / lam)


def data():
    lim = abs(ETA) + 2 * DETA
    print(f"MICROSCOPE: |eta| < {lim:.1e} (centre plus two errors); Cassini: |gamma - 1| < {abs(GAM) + 2 * DGAM:.1e}")
    for k, c in cases().items():
        eta = c["earth"] * (c["Ti"] - c["Pt"]) / (1 + c["earth"] * c["Pt"])
        g = -2 * c["proton"]**2 / (1 + c["proton"]**2)
        lam, m = least(c["proton"]**2)
        print(f"{k}\n    massless: eta {eta:+.2e} = {abs(eta) / lim:.0e} times the limit; gamma - 1 = {g:.4f} = {abs(g) / (abs(GAM) + 2 * DGAM):.0e} times; light bends {1 + c['proton']**2:.0f} times less than Einstein says for the same Newton constant; strength {c['proton']**2:.0f}: range < {lam:.1f} um, mass > {m:.1f} meV")
    lam, m = least(1)
    print(f"strength 1, control with the paper (38.6 um, 5.1 meV): {lam:.1f} um, {m:.1f} meV")


def hold():
    import sympy as sp
    p, q, a, b, f = sp.symbols("p q a b phi")
    V = a * sp.exp(p * f) + b * sp.exp(q * f)
    s = sp.solve(sp.diff(V, f), b)[0]
    print("V = a g^p + b g^q at rest: V'' / V =", sp.simplify((sp.diff(V, f, 2) / V).subs(b, s)))
    c1, c2, c3, g = sp.symbols("c1 c2 c3 g", positive=True)
    W = c1 * g**4 - c2 * g**6 + c3 * g**8
    r = sp.solve([W, sp.diff(W, g)], [c2, c3], dict=True)[0]
    print("three loop orders at rest with V = 0:", r, "; V'' =", sp.simplify((g * sp.diff(g * sp.diff(W, g), g)).subs(r)))
    # string amplitude: left factor (k.k' + P.P'), right factor k.k' (a right-only turn leaves no right charge)
    kk, m, n, P, al = sp.symbols("kk m n P alpha")
    grav = kk**2 - m**2 * n**2 / 2
    print("massless pole minus graviton minus forces:", sp.expand(kk * (kk + P) - grav - kk * P), " = alpha alpha' m^2 m'^2 / 2, so alpha alpha' = 1")
    x = x3_plain()
    g2 = 4 * PI / x
    Ms, V1 = np.sqrt(g2) * MP / 2, .1158
    print(f"M50 (R11109): V = +{V1} M_s^4, M_s = {Ms:.1e} GeV; sqrt(V'' / 2) / M_P = {np.sqrt(8 * V1) * Ms**2 / MP:.1e} GeV (a slope, not a mass); slope d ln V / d(canonical field / M_P) = {4 / np.sqrt(2):.2f}")
    print(f"three equal orders ask c2 g^2 / c1 = -2; a usual loop factor g^2/16 pi^2 is {g2 / 16 / PI**2:.1e}, so c2 has to be {2 / (g2 / 16 / PI**2):.0f} times its usual size")


# ---------------------------------------------------------------- string M64
def m64_string():
    import build_onetop as B
    here = pathlib.Path(B.__file__).parent
    f = next(p for p in (here / "../data/build_onetop_17.json", here / "build_onetop_17.json") if p.exists())
    d = json.load(open(f))
    LL = [v for v in B.locks() if B.sep(v)]
    s = B.Two(d["label"], LL, B.pairs(False), B.pairs(True), {six: B.second(six, 2)[0] for six in (False, True)})
    on = {}
    for nm, raw, x in d["on"]:
        a, = [a for a in range(len(s.w)) if s.s.nm[a] == nm and s.s.raw[a].tolist() == raw]
        on[a] = x
    return B, s, on


def matrix(s, A, on, seed=2):
    """first-order mass matrix among the labels A with drawn coefficients"""
    rng, idx = np.random.default_rng(seed), [(a, i) for a in A for i in range(s.s.m[a])]
    p, M = {x: i for i, x in enumerate(idx)}, np.zeros((len(idx),) * 2)
    for a in A:
        for b in A:
            if a <= b and set(on) & set(s.third(a, b)):
                for i in range(s.s.m[a]):
                    for k in range(s.s.m[b]):
                        M[p[a, i], p[b, k]] = M[p[b, k], p[a, i]] = rng.normal()
    return idx, M


def m64():
    B, s, on = m64_string()
    ON, v, X, m = np.array(list(on)), np.array(list(on.values())), s.s.X, s.s.m
    N = np.nonzero((s.w == 0).all(1))[0]
    P, tr = X[ON], m @ X
    z = float(-(v @ P) @ tr / (tr @ tr))                                 # D: sum q |S|^2 = - g1^2 M_P^2 trace / 192 pi^2
    g1 = 4 * PI / 12                                                     # two copies: 1/alpha of level one is half of 24
    S = np.sqrt(v / z * g1 / (192 * PI**2))                              # in units of M_P
    print("string", s.s.name(), "; fields on", len(ON), "; |S| / M_P from", S.min().round(4), "to", S.max().round(4), "; D error", float(abs(v @ P + z * tr).max()))
    idx, M = matrix(s, N, on)
    rk, r = np.linalg.matrix_rank(P, tol=1e-7), np.linalg.matrix_rank(M, tol=1e-8)
    br = sum((abs(x @ s.D.T) < 1e-6).all() for x in s.s.roots)
    print("neutral fields", len(idx), "; with a first-order mass at most", r, "; eaten", rk + br, "; light at least", len(idx) - r - rk - br, "; of them free sizes of the fields on", len(ON) - rk)
    # pull on the proton: colour thresholds, ten draws of the unknown coefficients
    w = np.where([s.w1[a, :2].any() for a in ON], S**2, 0)
    T = np.linalg.svd((P * S[:, None]).T)[2][rk:]                        # free sizes: moves with D = 0

    def logs(x, seed):
        rng, out, t = np.random.default_rng(seed), 0, dict(zip(ON.tolist(), x, strict=True))
        for k, db in (("Q", 2), ("u", 1), ("d", 1)):
            M = np.array([[sum(rng.uniform(.5, 1.5) * t[c] for c in s.third(a, b) if c in t) for b in s.sel([-x for x in B.KIND[k]])] for a in s.sel(B.KIND[k])], float)
            sv = np.linalg.svd(M)[1]
            out += db * np.log(sv[sv > 1e-9 * sv.max()]).sum()
        return out
    force = []
    for seed in range(10):
        grad = np.array([(logs(S * 1.001**e, seed) - logs(S * 1.001**-e, seed)) / (2 * np.log(1.001)) for e in np.eye(len(ON))])
        grad -= 6 * w / w.sum()                                          # the heavy colour octet of the two copies
        force.append(float(((T @ (grad / S / 9))**2).sum()))             # d ln Lambda / d(|S| / M_P)
    print("exponents of the colour thresholds over the fields on (last draw):", grad.round(2).tolist())
    print("force of the three free sizes between protons / gravity, ten draws:", np.round(np.sort(force), 0).tolist())
    print("pull on a light mass with one value, M_P / |S|: from", round(1 / S.max(), 1), "to", round(1 / S.min(), 1), "before projecting; largest after projecting", round(float(np.linalg.norm(T / S, axis=0).max()), 1))


def hidden(path=None, tl=6):
    B, s, _ = m64_string()
    src = inspect.getsource(B.solve)
    assert src.count("len(null) == 4") == 1                              # the same solver, with more forces allowed to stay
    ns = dict(vars(B))
    exec(src.replace("len(null) == 4", "len(null) == len(s.D)"), ns)
    X, R, out = s.s.X, s.s.roots, []
    free = [i for i in range(len(R)) if (abs(R[i] @ s.D.T) < 1e-6).all()]
    comps, left = [], set(free)
    while left:
        st, c = [left.pop()], []
        while st:
            a = st.pop()
            c.append(a)
            n = [b for b in left if abs(R[a] @ R[b]) > 1e-6]
            left -= set(n)
            st += n
        if len(c) == 12:
            comps.append(sorted(c))
    index = lambda K, z=None: float(sum((w if z is None else w * (z[i]**2).sum()) for i, w in enumerate(K)))  # noqa: E731
    for j, c in enumerate(sorted(comps)):
        K, a0 = R[c], R[c][0]
        print("hidden SU(4) number", j, ": index of its matter", index([m * (x @ a0 / 2)**2 for x, m in zip(X, s.s.m, strict=True)]), "; b = 12 - index")
        t = copy.copy(s)
        t.s = copy.copy(s.s)
        t.s.roots, t.D = np.delete(R, c, 0), np.vstack([s.D, np.linalg.svd(K)[2][:3]])
        ch = sorted(set(np.nonzero((abs(X @ K.T) > 1e-6).any(1))[0].tolist()))
        for h in [a for a in s.sel((0, 0, 1, 3)) if s.U[a] and (s.w[a] == s.w1[a]).all()]:
            ban = {c for b in s.sel((0, 0, -1, -3)) for c in s.third(h, b)} | set(ch)
            want = [sorted({c for a in s.sel(B.KIND[k]) for c in s.third(a, b)} - ban) for k in "Qu" for b in s.sel([-x for x in B.KIND[k]])]
            wish = [q for x in ch if X[x] @ a0 > .5 if (q := sorted({c for y in ch for c in s.third(x, y)} - ban))]
            r, msg = ns["solve"](t, want, wish, ban, tl)
            if r is None:
                print("    Higgs kept light", s.tag(h), ": no point of this form;", msg)
                continue
            idx, M = matrix(s, ch, r[0].tolist())
            ev, U = np.linalg.eigh(M)
            T = index([(X[a] @ a0 / 2)**2 for a, _ in idx], U[:, abs(ev) < 1e-9])
            print("    Higgs kept light", s.tag(h), ": point with", len(r[0]), f"fields on, D error {r[2]:.0e}, our forces and this SU(4) left; index of the matter still light at first order", round(T, 6), ", b =", round(12 - T, 6), ";", msg)
            out.append({"kept SU(4)": j, "higgs": s.tag(h), "light index": T, "D": r[2], "on": [[s.s.nm[a], s.s.raw[a].tolist(), round(float(x), 6)] for a, x in zip(r[0], r[1], strict=True)]})
    if path:
        json.dump({"string": "M64 = string 17 of build_onetop", "points": out}, open(path, "w"), indent=0)


if __name__ == "__main__":
    a = sys.argv[1:]
    {"couple": couple, "data": data, "hold": hold, "m64": m64, "hidden": hidden}[a[0]](*a[1:])
