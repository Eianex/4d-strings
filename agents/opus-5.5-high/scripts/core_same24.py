# ruff: noqa: E501
r"""core-same24: gravity, colour, weak force and hypercharge from one closed string (report core-same24.md, R14120 to R14139).

tree     g^2 k = 32 pi G / alpha' from two classical facts (momentum charge q^2 = 16 pi G (n/R)^2, exchange n/R <-> wR/alpha') and the SU(2) at R^2 = alpha'
running  Standard Model at two loops in the three forces and top (one loop for the top), start of 1307.3536 at M_t, inputs of the PDG 2026; DR scheme at the string
scale    M_s = e^((1-gamma)/2) 3^(-3/4) / (4 pi) g M_Planck (hep-th/9205070), g the common strength
matter   vector-like pairs as steps at their mass, two loops; least number of pairs by linear programmes
Run: python core_same24.py OUT.txt FIGURE.png   (about twenty seconds)
"""

import sys
from itertools import combinations_with_replacement

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, linprog

PI, MP = np.pi, 1.22089e19
C = np.exp((1 - np.euler_gamma) / 2) * 3**-.75 / (4 * PI) * MP                 # M_s = C g
MZ, FLOOR = 91.19, 1.5e3
IN = {"a3": (.1180, .0009), "mt": (172.60, .6), "mw": (80.3625, .008)}         # M_t: 0.27 of measurement and 0.5 of definition
CG = np.array([3., 2., 0.])
F = {"Q": (3, 2, 1 / 6), "u": (3, 1, 2 / 3), "d": (3, 1, -1 / 3), "L": (1, 2, 1 / 2), "e": (1, 1, 1.), "X": (3, 2, -5 / 6)}


def piece(c, w, y, num, scalar=False):
    """one and two loop coefficients (order colour, weak, Y) of num Weyl fermions or complex scalars"""
    s = num * np.array([(c == 3) / 2 * w, (w == 2) / 2 * c, c * w * y * y])
    q = np.array([4 / 3 * (c == 3), 3 / 4 * (w == 2), y * y])
    if scalar:
        return s / 3, 4 * np.outer(s, q) + np.diag(2 / 3 * CG * s)
    return 2 / 3 * s, 2 * np.outer(s, q) + np.diag(10 / 3 * CG * s)


def total(*p):
    return sum(x[0] for x in p), sum(x[1] for x in p)


SM = total((-11 / 3 * CG, -34 / 3 * np.diag(CG**2)), *(piece(*F[k], 3) for k in "QudLe"), piece(*F["L"], 1, True))
PAIR = {k: piece(*v, 2) for k, v in F.items()}
TOP = np.array([2, 3 / 2, 17 / 6])


def start(a3=.1180, mt=172.60, mw=80.3625):
    t, s, w = mt - 173.34, (a3 - .1184) / .0007, (mw - 80.384) / .014
    g = np.array([1.1666 + .00314 * s - .00046 * t, .64779 + .00004 * t + .00011 * w, .35830 + .00011 * t - .00020 * w])
    return np.log(mt), np.r_[4 * PI / g**2, .93690 + .00556 * t - .00042 * s]


def run(content=(), loops=2, **k):
    """content: ((name, number, mass), ...); returns the function ln mu -> 1/alpha (3, 2, Y), MS scheme"""
    t0, z = start(**k)
    ends = sorted({t0, *(np.log(m) for *_, m in content), np.log(1e20)})
    parts = []
    for a, b in zip(ends, ends[1:], strict=False):
        on = [tuple(n * x for x in PAIR[f]) for f, n, m in content if np.log(m) <= a + 1e-9]
        b1, b2 = total(SM, *on)

        def rhs(t, y, b1=b1, b2=b2):
            al, h = 1 / y[:3], y[3]**2
            d = -b1 / (2 * PI) - (loops > 1) * (b2 @ al / (8 * PI**2) - TOP * h / (32 * PI**3))
            return np.r_[d, y[3] / (16 * PI**2) * (4.5 * h - 4 * PI * (8 * al[0] + 9 / 4 * al[1] + 17 / 12 * al[2]))]
        s = solve_ivp(rhs, (a, b), z, rtol=1e-9, atol=1e-11, dense_output=True)
        parts.append((a, b, s.sol))
        z = s.y[:, -1]
    return lambda t: next(f for a, b, f in parts if t <= b)(t)[:3]


def string(f, k3=1, k2=1, dr=True):
    """string scale fixed by gravity and the weak force: (M_s, A, 1/alpha in DR), A = 1/alpha of the string"""
    off = CG / (12 * PI) * dr
    g = lambda t: C * np.sqrt(4 * PI * k2 / (f(t) - off)[1])                   # noqa: E731
    t = brentq(lambda t: t - np.log(g(t)), np.log(1e15), np.log(9e19))
    a = f(t) - off
    return np.exp(t), a[1] / k2, a


def split(f):
    v = string(f)[2]
    return v[0] - v[1]


def cross(f):
    return np.exp(brentq(lambda t: f(t)[0] - f(t)[1], np.log(1e12), np.log(1e19)))


def tree(say):
    # alpha' = 1, G = 1: force charge of (n, w) on a circle, q.q' = 16 pi G (n n'/R^2 + w w' R^2) = 8 pi G (pL.pL' + pR.pR')
    q = lambda n, w: 16 * PI * (n * n + w * w)                                 # noqa: E731
    pl, pr = 1 + 1, 1 - 1
    say(f"tree: at R^2 = alpha', n = w = 1: pL^2 = {pl**2}/alpha', pR = {pr}; q^2 = {q(1, 1) / PI:.0f} pi G/alpha' = g^2 (level 1, charge 1 of an SU(2) current)")
    say(f"      so g^2 k = 32 pi G/alpha', 1/sqrt(alpha') = {MP / np.sqrt(32 * PI):.4g} g GeV; with the one-loop constant M_s = {C:.4g} g GeV, ratio {C / MP * np.sqrt(32 * PI):.4f}")


def data(say):
    say("\nmeasured forces, known particles only (1/alpha in DR at the string)")
    for name, loops in (("one loop", 1), ("two loops", 2)):
        f = run(loops=loops)
        m, a, v = string(f)
        say(f"  {name}: M_s {m:.3g}  1/alpha colour {v[0]:.2f} weak {v[1]:.2f} Y {v[2]:.2f} (3/5 of it {.6 * v[2]:.2f});  colour - weak {v[0] - v[1]:+.2f};  k_Y needed {v[2] / v[1]:.3f} (weak) {v[2] / v[0]:.3f} (colour);  colour and weak cross at {cross(f):.3g}")
    f = run()
    ref = string(f)[2]
    r = f(np.log(1.2209e19))
    say(f"  control, at M_Planck: g3 {np.sqrt(4 * PI / r[0]):.4f} g2 {np.sqrt(4 * PI / r[1]):.4f} gY {np.sqrt(4 * PI / r[2]):.4f}")
    err = []
    for k, (c, d) in IN.items():
        u, w = (string(run(**{k: c + s * d})) for s in (1, -1))
        x = [(u[2][0] - u[2][1] - w[2][0] + w[2][1]) / 2, (.6 * (u[2][2] - w[2][2]) - (u[2][1] - w[2][1])) / 2]
        err.append(x)
        say(f"  {k} +- {d}: colour - weak {x[0]:+.3f}, (3/5) Y - weak {x[1]:+.3f}")
    err = np.sqrt((np.array(err)**2).sum(0))
    miss = ref[0] - ref[1]
    say(f"  MISMATCH colour - weak at the string scale: {miss:.2f} +- {err[0]:.2f};  hypercharge with 5/3: {.6 * ref[2] - ref[1]:.2f} +- {err[1]:.2f}")
    say(f"  as string correction: Delta(weak) - Delta(colour) = {-4 * PI * miss:.1f}, Delta(Y)/kY - Delta(weak) = {4 * PI * (.6 * ref[2] - ref[1]):.0f} (typical sizes: order 1)")
    a3 = brentq(lambda x: split(run(a3=x)), .118, .18)
    say(f"  alpha_3(M_Z) that would make the mismatch zero: {a3:.4f}, measured 0.1180 +- 0.0009 (matching of 1307.3536 linearised: rough)")
    for d in (-5, 5):                                                          # common shift of all 1/alpha: scale moves, difference hardly
        t = brentq(lambda t, d=d: t - np.log(C * np.sqrt(4 * PI / (f(t)[1] + d))), np.log(1e15), np.log(9e19))
        v = f(t) - CG / 12 / PI
        say(f"  common string shift {d:+d} in 1/alpha: M_s {np.exp(t):.3g}, colour - weak {v[0] - v[1]:.2f}")
    m, x = string(f)[0], cross(f)
    say("  chance that the crossing falls this near, scale equally likely per factor ten:")
    for lo, hi in ((1e3, 1e19), (1e10, 1e19), (1e2, 1e40)):
        near = np.log10(m / x)
        say(f"    {lo:.0e} to {hi:.0e} GeV: {(min(np.log10(hi / m), near) + near) / np.log10(hi / lo):.2f}")
    return f, miss


def levels(say):
    say("\nwhole free charges at every mass (k_Y = 4 N - k2 - 4 k3 / 3), equal levels, 1.15 <= k_Y/k <= 1.35:")
    say("  " + "; ".join(f"k = {k}: {4 * n / k - 7 / 3:.3f}" for k in range(1, 13) for n in range(1, 4 * k) if 1.15 <= 4 * n / k - 7 / 3 <= 1.35))


def matter(say, f):
    say("\nextra matter")
    for x in "ud":
        g = lambda t, x=x: split(run(((x, 1, np.exp(t)),)))  # noqa: E731
        t = brentq(g, np.log(1e6), np.log(2e17))
        m, a, v = string(run(((x, 1, np.exp(t)),)))
        say(f"  one {x} pair at {np.exp(t):.2g} GeV joins colour, weak and gravity: M_s {m:.3g}, 1/alpha {a:.1f}, k_Y needed {v[2] / a:.3f}")
    # k_Y = 5/3: x_i = (sum over the n_i pairs of ln(M_s/m)) / 2 pi, one loop for the pairs on top of the two-loop Standard Model
    names = ("Q", "u", "d", "L", "e")
    b = np.array([PAIR[k][0] for k in names]).T
    ok = {}
    for tot in range(1, 6):
        for c in combinations_with_replacement(range(5), tot):
            n = np.bincount(c, minlength=5)
            worst = 9.
            for a in np.arange(12., 48.6, .5):                                 # 1/alpha of the string after the extra matter
                ms = C * np.sqrt(4 * PI / a)
                need = (f(np.log(ms)) - CG / 12 / PI) - np.array([1, 1, 5 / 3]) * a
                cap = n * np.log(ms / FLOOR) / (2 * PI)
                r = linprog([0] * 5 + [1], A_ub=np.block([[b, -np.array([[1], [1], [5 / 3]])], [-b, -np.array([[1], [1], [5 / 3]])]]), b_ub=np.r_[need, -need], bounds=[(0, v) for v in cap] + [(0, None)])
                if r.status == 0 and r.fun < worst:
                    worst, best = r.fun, (a, r.x[:5])
            if worst < .15:
                ok["".join(f"{v}{k} " for k, v in zip(names, n, strict=True) if v)] = (worst, *best, n)
        if ok:
            break
    say(f"  k_Y = 5/3, pairs with whole charges above {FLOOR:.0f} GeV, each kind at its mean mass, miss under 0.15: least number of pairs {tot}")
    for k, (w, a, x, n) in ok.items():
        ms = C * np.sqrt(4 * PI / a)
        say(f"    {k}: miss {w:.2f}, 1/alpha {a:.1f}, M_s {ms:.2g}, mean masses " + ", ".join(f"{q} {ms * np.exp(-2 * PI * y / m):.1g}" for q, y, m in zip(names, x, n, strict=True) if m))
    # two-loop check of a set with everything explicit
    from scipy.optimize import least_squares
    for k in ok:
        n = ok[k][3]
        kinds = [(q, m) for q, m in zip(names, n, strict=True) if m]

        def res(z, kinds=kinds):
            m, a, v = string(run([(q, c, np.exp(y)) for (q, c), y in zip(kinds, z, strict=True)]))
            return np.array([v[0] - a, .6 * v[2] - a])
        z0 = [np.clip(np.log(C * np.sqrt(4 * PI / ok[k][1])) - 2 * PI * y / m, np.log(FLOOR) + .1, 39) for y, m in zip(ok[k][2], n, strict=True) if m]
        r = least_squares(res, z0, bounds=(np.log(FLOOR), np.log(2e17)), diff_step=1e-3)
        m, a, v = string(run([(q, c, np.exp(y)) for (q, c), y in zip(kinds, r.x, strict=True)]))
        say(f"    two loops {k}: miss {np.abs(r.fun).max():.2f}, M_s {m:.2g}, 1/alpha {a:.1f}, masses " + ", ".join(f"{q} {np.exp(y):.2g}" for (q, _), y in zip(kinds, r.x, strict=True)))
    say("  levels (k3, k2, k_Y) = (2, 1, 13/3), three Q pairs of one mass (hep-ph/0606012 finds 653 to 823 GeV):")
    for a3 in (.1171, .1180, .1189):
        g = lambda t, a3=a3: (lambda r: r[2][0] - 2 * r[1])(string(run((("Q", 3, np.exp(t)),), a3=a3)))  # noqa: E731
        t = brentq(g, np.log(200), np.log(1e6))
        m, a, v = string(run((("Q", 3, np.exp(t)),), a3=a3))
        say(f"    alpha_3 {a3}: mass {np.exp(t):.0f} GeV, M_s {m:.3g}, k_Y needed {v[2] / a:.3f} against 4.333")


def sizes(say, miss):
    say("\nsize of one plane needed if the string alone corrects: Delta_a - Delta_b = -db ln(T U |eta(T) eta(U)|^4), U = i")
    eta = lambda y: -PI * y / 12 + np.log(1 - np.exp(-2 * PI * y * np.arange(1, 60))).sum()  # noqa: E731
    h = lambda T: -np.log(T) - 4 * (eta(T) + eta(1.))                          # noqa: E731
    say(f"  at T = 1: {h(1.):.2f} per unit of db, {h(1.) / 4 / PI:.2f} in 1/alpha")
    for db in (1, 3, 10):
        need = [brentq(lambda T, x=x, db=db: db * (h(T) - h(1.)) / 4 / PI - x, 1, 1e4) for x in (miss, 11.65)]
        say(f"  db = {db}: T = {need[0]:.0f} for colour - weak, {need[1]:.0f} for hypercharge (extra over T = 1)")


def figure(path, f):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, soft = "#0b0b0b", "#52514e"
    col = {"colour": "#2a78d6", "weak": "#1baf7a", "Y": "#eda100", "gravity": "#4a3aa7"}
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.8), gridspec_kw={"width_ratios": [1.25, 1]}, facecolor="#fcfcfb")
    m = string(f)[0]
    for i, a in enumerate(ax):
        x = np.linspace(2.3, 19, 300) if i == 0 else np.linspace(16, 18.3, 200)
        v = np.array([f(t * np.log(10)) - CG / 12 / PI for t in x])
        grav = 4 * PI * (C / 10**x)**2
        for k, y in (("colour", v[:, 0]), ("weak", v[:, 1]), ("Y", .6 * v[:, 2]), ("gravity", grav)):
            a.plot(x, y, color=col[k], lw=2)
        a.axvline(np.log10(m), color=soft, lw=.8, ls=":")
        a.set_facecolor("#fcfcfb")
        a.grid(color="#e6e5e1", lw=.6)
        a.spines[["top", "right"]].set_visible(False)
        a.tick_params(colors=soft)
        a.set_xlabel("escala de energía, 10 elevado a x GeV", color=soft)
    ax[0].set(xlim=(2, 19), ylim=(0, 65), ylabel="1 ÷ intensidad")
    ax[1].set(xlim=(16, 18.3), ylim=(33, 53), xticks=[16, 17, 18], yticks=[35, 40, 45, 50])
    ax[0].set_title("Las cuatro líneas, sin añadir nada", loc="left", color=ink, fontsize=11)
    ax[1].set_title("Ampliación junto a la escala de la cuerda", loc="left", color=ink, fontsize=11)
    ax[0].text(9.2, 21.5, "color", color=ink)
    ax[0].text(5, 36.5, "débil", color=ink)
    ax[0].text(4.4, 57.5, "hipercarga ÷ (5/3)", color=ink)
    ax[0].text(17.05, 60.5, "gravedad", color=ink, ha="right")
    c, w = string(f)[2][:2]
    ax[1].annotate("", (np.log10(m) + .03, c), (np.log10(m) + .03, w), arrowprops={"arrowstyle": "<->", "color": ink, "lw": 1})
    ax[1].text(np.log10(m) + .09, (c + w) / 2 - 1.9, f"faltan {c - w:.1f}".replace(".", ","), color=ink)
    ax[1].text(18.28, 51.4, "color", color=ink, ha="right")
    ax[1].text(18.28, 46.6, "débil", color=ink, ha="right")
    ax[1].text(16.05, 38.6, "hipercarga ÷ (5/3)", color=ink)
    ax[1].text(17.3, 51.2, "gravedad", color=ink, ha="right")
    fig.tight_layout()
    fig.savefig(path, dpi=140)


if __name__ == "__main__":
    out = []

    def say(s):
        print(s)
        out.append(s)
    tree(say)
    f, miss = data(say)
    levels(say)
    sizes(say, miss)
    matter(say, f)
    if len(sys.argv) > 2:
        open(sys.argv[1], "w").write("\n".join(out) + "\n")
        figure(sys.argv[2], f)
