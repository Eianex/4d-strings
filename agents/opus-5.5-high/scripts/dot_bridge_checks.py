"""Checks of model dot's results for the Opus line (part 1 of reports/local-dot-bridge.md).

levels      issue 798: level of the three SU(3) of transposition orbit 0 (R5031), from the toral form.
            Each surviving root is J = E_a + E_sigma(a) with a, sigma(a) orthogonal roots of norm 2,
            so H = a + sigma(a) has [H, J] = 2 J and H(z)H(0) ~ 4/z^2 = 2k/z^2.
products    issue 823: the up products of degree 8 of orbit 5, 114 (R6037) against 174 (dot).
threshold   issue 827: closed form of R6039 against dot's sum over six even Gamma(2,2) lattices
            (Dixon-Kaplunovsky-Louis integral, -log(T_2 |eta(T)|^4) for each), and the size at V = 64.
universal   issue 827: int_F [(3/pi tau_2 completed) E2 E4 E6/eta^24 - j + 1008]/12 = 4 pi, the
            number that turns b/k into b/k - 12 in the absolute slope (compare R6044).

Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE [levels] [products DOT_SCRIPT]
(DOT_SCRIPT = opus_e6_orbit5_local_pc_global.py of origin/dot; read only)
"""

import importlib.util
import sys
from collections import Counter

import numpy as np

PI = np.pi


def levels():
    import e6_no_susy_orbits as no
    d = no.setup(0)
    roots = [no.root_system(f, d["gi"]) for f in d["simple"]]
    print("rank of I", d["orb"].I.r, "det", round(1 / np.linalg.det(d["gi"])))
    for r in roots:
        norms = np.unique(np.round([x @ d["gi"] @ x for x in r], 6))
        print(len(r), "roots, norm", norms, "level 2/norm =", 2 / norms)


def products(path):
    import e6_local_pictures as lp
    import e6_orbit5_yukawa_degree as yd
    spec = importlib.util.spec_from_file_location("dotpc", path)
    dot = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(dot)
    theirs = set(dot.Audit(yd.MULT).global_terms("up", 8)[1])
    local = lp.Local(yd.MULT)
    ours = {(e, c) for e, c in yd.terms("up", 8)[1] if local.ok(tuple(sorted(e + c)))}
    assert ours < theirs
    extra = theirs - ours
    colour, weak = (9, 39), (8, 38)                    # octets of the colour and of the weak SU(3)
    assert [yd.MULT[i]["rep"] for i in colour + weak] == ["8C", "8C", "8B", "8B"]
    bad = sum(any(i in colour for i in c) for _, c in extra)
    good = sum(any(i in weak for i in c) and not any(i in colour for i in c) for _, c in extra)
    print("up, degree 8:", len(ours), "ours,", len(theirs), "dot; extra with a colour octet vev", bad,
          ", with a weak octet vev only", good, "; correct number", len(ours) + good)


def eta(t):
    q = np.exp(2j * PI * t)
    return np.exp(PI * 1j * t / 12) * np.prod(1 - q ** np.arange(1, 400))


def threshold():
    from e6_thresholds import closed
    for vol in (2, 4, 16, 64, 200):
        t = vol / np.sqrt(3)
        ts = (1j * t, 3j * t, (1 + 1j * t) / 4, (1 + 3j * t) / 4)
        s = [np.log(x.imag * abs(eta(x))**4) for x in ts]
        print("V", vol, "R6039", closed(vol), "dot's combination", s[0] + s[1] - s[2] - s[3],
              "ratio", closed(vol) / (s[0] + s[1] - s[2] - s[3]))
    print("V = 64, difference of 1/alpha:", .031 - closed(64) / (4 * PI))


def universal(n=60):
    k = np.arange(1, 80)

    def sig(p):
        return np.array([sum(float(d)**p for d in range(1, m + 1) if m % d == 0) for m in k])
    s1, s3, s5 = sig(1), sig(3), sig(5)
    x, w = np.polynomial.legendre.leggauss(n)
    tot = 0.
    for a, wa in zip(x / 4 + .25, w / 4, strict=True):      # tau_1 in (0, 1/2), doubled
        lo = np.sqrt(1 - a * a)
        for hi, l0 in ((2., lo),):
            for b, wb in zip((x + 1) / 2 * (hi - l0) + l0, w / 2 * (hi - l0), strict=True):
                t = a + 1j * b
                q = np.exp(2j * PI * t * k)
                e2, e4, e6 = 1 - 24 * s1 @ q, 1 + 240 * s3 @ q, 1 - 504 * s5 @ q
                d = eta(t)**24
                f = ((e2 - 3 / (PI * b)) * e4 * e6 / d - e4**3 / d + 1008) / 12
                tot += 2 * wa * wb * f.real / b**2
    # tail above tau_2 = 2 (tau_1 integral exact): q^0 terms, -264 - 744 + 1008 = 0 and -240 for E4 E6/eta^24
    tail = 3 / PI * 240 / (2 * 4) / 12
    print("universal integral / 4 pi =", (tot + tail) / (4 * PI))


if __name__ == "__main__":
    threshold()
    universal()
    if "levels" in sys.argv:
        levels()
    if "products" in sys.argv:
        products(sys.argv[sys.argv.index("products") + 1])
