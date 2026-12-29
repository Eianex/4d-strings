# ruff: noqa: E501
r"""CORE-25: the permutation of 24 left strands as the home of the law (report core-strands.md, R11180 to R11199).

  rotation  the 24 x 24 left rotation of the A2^11 string and of the E8 x E8 string is the same one; what space can occupy
  vacua     lowest left energy of the 18 powers: unshifted, class (3,1,1), class (3,3,3); and of the second writing on E6^3 A2^2
  lists     left states of the class of g by level: both writings of SU(3)^7 against each other, unshifted and (3,1,1); product test
  traces    trace of g on space + all left currents, from the stored massless spectra
  matter    massless fields of the class of g: how the left side pays, what they are, how many are net
  orders    orders 1 to 12, 14, 15, 23: cycle shapes with lowest energy -1/N against right turns with the same energy
Exact fractions (E6 vectors: integers in floating arrays, energies rounded to 1/216 and asserted).
Inputs: /tmp/a2-11-build (a2_11_build.py glue, model 2 Z6I-swap; a2_11_shifts.py count, run Z6I-swap 18 311 | 333; a2_11_second.py run Z6I-swap 0).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_strands.py rotation | ... | all
"""
import itertools
import pickle
import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import ceil, gcd

import a2_11_build as ab
import a2cubed_lattices as al
import numpy as np
from core_invariant import product_form, towers

CYC = (2, 3, 6)
OM = (F(2, 3), F(1, 3))
STORE = {"unshifted": "model_2_Z6I-swap", "(3,1,1)": "shift_Z6I-swap_18_311_0", "(3,3,3)": "shift_Z6I-swap_18_333_0"}


def load(name):
    return pickle.loads((ab.TMP / f"{name}.pkl").read_bytes())


def rotation():
    import sympy as sp
    x = sp.symbols("x")
    perm = sp.prod([(x**d - 1)**2 for d in (1, 2, 3, 6)])
    e8 = sp.cancel(sp.prod([(x**d - 1) / (x - 1) for d in CYC]))                 # Coxeter element of A1 A2 A5 inside E8
    print("   A2^11, D = 4: 2 of space + 22 permuted; E8 x E8: two blocks turned, 8 left alone")
    print("   same characteristic polynomial (so the same rotation of 24 vibrations up to a change of axes):", sp.expand(perm - e8**2 * (x - 1)**8) == 0)
    print("   directions left alone by the rotation:", sp.Poly(perm, x).degree() - sp.Poly(sp.cancel(perm / (x - 1)**8), x).degree(), "= one per cycle; single strands among them: 2")
    print("   order 2 part, order 3 part: directions left alone", [sum(2 * gcd(d, k) for d in (1, 2, 3, 6)) for k in (3, 2)])


# ------------------------------------------------------------------ first writing: eleven planes A2 and a shift of order 18
@cache
def plane(cls, shift, d, cut):
    """{energy: number} of |s + shift|^2 / (2 d), s in A2 + cls OMEGA"""
    out = Counter()
    R = 14
    u0 = [cls * o + t for o, t in zip(OM, shift, strict=True)]
    for a, b in itertools.product(range(-R, R + 1), repeat=2):
        x, y = u0[0] + a, u0[1] + b
        e = (x * x + y * y - x * y) / d
        if e <= cut:
            out[e] += 1
    assert all(abs(t) < 6 for t in u0)
    return out


def red(t):
    """a shift modulo A2, to keep the box small"""
    return tuple(x - round(x) for x in t)


class First:
    def __init__(self, name):
        res = load(STORE[name])
        code = np.array(res["code"], int)
        self.words = [tuple(w) for w in al.span3([list(v) for v in al.null3(code, 11)[0]]).tolist()]
        assert len(self.words) == 3**7
        v = res.get("v") or (0,) * 6
        n = res.get("N", 6)
        ib = [[F(int(x.p), int(x.q)) for x in row] for row in res["I"].tolist()]
        amb = [sum(F(int(a), n) * r[j] for a, r in zip(v, ib, strict=True)) for j in range(28)]
        self.h, at = [], 0
        for c in CYC:
            blocks = {tuple(amb[2 * (at + k):2 * (at + k) + 2]) for k in range(c)}
            assert len(blocks) == 1
            self.h.append(blocks.pop())
            at += c

    def parts(self, k):
        """subcycles of sigma^k: (cycle, blocks, length)"""
        at = 0
        for i, c in enumerate(CYC):
            n = gcd(c, k)
            for j in range(n):
                yield i, [at + (j + k * m) % c for m in range(c // n)], c // n
            at += c

    def vacuum(self, k):
        return -sum(F(2 * gcd(d, k)**2, 24 * d) for d in (1, 2, 3, 6))

    def lowest(self, k):
        ps = list(self.parts(k))
        tab = [[min(plane(c, red(tuple(d * k * t for t in self.h[i])), d, F(2))) for c in range(3)] for i, _, d in ps]
        return min(sum(t[sum(w[b] for b in bl) % 3] for t, (_, bl, _) in zip(tab, ps, strict=True)) for w in self.words)

    def charges(self, k, cut):
        """{p^2/2: number} in the class of sigma^k, k prime to 6"""
        ps = list(self.parts(k))
        out = Counter()
        for cl in {tuple(sum(w[b] for b in bl) % 3 for _, bl, _ in ps) for w in self.words}:
            tot = Counter({F(0): 1})
            for c, (i, _, d) in zip(cl, ps, strict=True):
                tot = conv(tot, plane(c, red(tuple(d * k * t for t in self.h[i])), d, cut), cut)
            out += tot
        return out


def conv(a, b, cut):
    out = Counter()
    for x, m in a.items():
        for y, n in b.items():
            if x + y <= cut:
                out[x + y] += m * n
    return out


def vib(shape, cut):
    """free vibrations {energy: number} of cycles {length: number}"""
    out = Counter({F(0): 1})
    for d, n in shape.items():
        for _ in range(n):
            for m in range(1, int(cut * d) + 1):
                new = Counter()
                for e, k in out.items():
                    j = 0
                    while e + j * F(m, d) <= cut:
                        new[e + j * F(m, d)] += k
                        j += 1
                out = new
    return out


# ------------------------------------------------------------------ second writing: E6^3 A2^2, two E6 and two A2 exchanged
CART = np.array(al.cartan("6")).astype(int)
INV = np.linalg.inv(CART)
W4, G1 = np.round(3 * INV[3]).astype(int), np.round(3 * np.array(al.GEN["6"], float)).astype(int)    # in thirds


@cache
def e6(cls, k, d, cut):
    """{energy: number} of |s + k w4/3|^2 / (2 d), s in E6 + cls (class of the glue); coordinates in units of 1/9"""
    u = (3 * cls * G1 + k * W4) % 9
    top = float(2 * d * cut)
    lim = [int(np.sqrt(top * INV[i, i]) + 2) for i in range(6)]
    ax = [9 * np.arange(-m - 1, m + 1) + int(u[i]) for i, m in enumerate(lim)]
    rest = np.stack(np.meshgrid(*ax[1:], indexing="ij"), -1).reshape(-1, 5)
    out = Counter()
    qr = np.einsum("ni,ij,nj->n", rest, CART[1:, 1:], rest)
    lr = rest @ CART[1:, 0]
    for x in ax[0]:
        q = qr + 2 * x * lr + CART[0, 0] * x * x                                  # 81 |v|^2
        q = q[q <= 81 * top + 1e-9]
        for val, n in zip(*np.unique(q, return_counts=True), strict=True):
            out[F(int(val), 162 * d)] += int(n)
    return out


def second_charges(k, cut):
    """{p^2/2: number}, odd k: E6 with shift k w4/3, exchanged pair with s = x2 + x3 + 2 k w4/3, exchanged A2 pair without shift"""
    out = Counter()
    for c in range(3):
        out += conv(e6(c, k, 1, cut), e6(-c % 3, 2 * k, 2, cut), cut)
    a2 = Counter()
    for c in range(3):
        a2 += plane(c, (F(0), F(0)), 2, cut)
    return conv(out, a2, cut)


def second_lowest(k):
    if k % 2:
        return min(second_charges(k, F(1)))
    low = [min(e6(c, k, 1, F(2))) for c in range(3)]
    return min(low[a] + low[b] + low[-(a + b) % 3] for a in range(3) for b in range(3))


def vacua():
    names = list(STORE)
    fs = {n: First(n) for n in names}
    print("   power | cycles alone | lowest left energy: unshifted, (3,1,1), (3,3,3)")
    got = {}
    for k in range(18):
        row = [fs[n].vacuum(k) + fs[n].lowest(k) for n in names]
        got[k] = row
        print(f"   {k:2d} | {fs[names[0]].vacuum(k)} |", ", ".join(str(x) for x in row))
    print("   after dividing by g^6 (pure left shift of order 3): energies must be multiples of 1/(order of the rotation g^k); first allowed value >= the lowest of k, k + 6, k + 12")
    print("   (the values 0 are reached: massless states are stored in those classes)")
    for k in range(1, 6):
        m = 6 // gcd(6, k)
        print(f"   {k} |", ", ".join(str(F(ceil(min(got[(k + 6 * j) % 18][i] for j in range(3)) * m), m)) for i in range(3)),
              "| second writing of (3,3,3): vibrations alone", F(-1, 2) if k % 2 else F(-1), "lowest", (F(-1, 2) if k % 2 else F(-1)) + second_lowest(k))


def show(tot, e0, step):
    s = {}
    for e, n in tot.items():
        s[e] = n
    lo, hi = min(s), max(s)
    assert all(((e - lo) / step).denominator == 1 for e in s)
    m = int((hi - lo) / step)
    c, _, a = product_form(s, step, m)
    print("      first energy", e0 + lo, "| states per level of", step, ":", [s.get(lo + j * step, 0) for j in range(m + 1)])
    try:
        t = {str(x): y for x, y in towers(a, int(1 / step)).items() if y} if m >= 2 / step and all(x.denominator == 1 for x in a) else None
    except AssertionError:
        t = None
    print("      product of free towers:", f"{c} x {t}" if t else f"no; first exponents {[str(x) for x in a[:8]]}")


def lists():
    cut = F(3, 2)
    shape = vib({1: 2, 2: 2, 3: 2, 6: 2}, F(7, 3))
    print("   vibrations at a fixed charge (all cases):")
    show(shape, F(-1, 6), F(1, 6))
    res = {}
    for n in STORE:
        f = First(n)
        print("  ", n)
        tot = Counter()
        for k in ((1,) if n == "unshifted" else (1, 7, 13)):
            ch = f.charges(k, cut)
            one = conv(ch, shape, cut)
            print(f"      power {k}: smallest p^2/2 = {min(ch)}, charges there {ch[min(ch)]}; zero charge present: {F(0) in ch}")
            tot += Counter({e: x for e, x in one.items() if (6 * e).denominator == 1})    # g^6 = 1 asks for energies in sixths
        show(tot, F(-1, 6), F(1, 6))
        res[n] = tot
    ch = second_charges(1, cut + F(1, 3))
    tw = conv(ch, vib({1: 8, 2: 8}, cut + F(1, 3)), cut + F(1, 3))
    print("   second writing of (3,3,3), cycles 1^8 2^8")
    show(tw, F(-1, 2), F(1, 6))
    a = {e - F(1, 6): n for e, n in res["(3,3,3)"].items()}
    b = {e - F(1, 2): n for e, n in tw.items()}
    print("   the two writings of SU(3)^7 give the same list:", a == b, "| levels compared", len(b))


def unit(i, s):
    return tuple(F(s) if j == i else F(0) for j in range(4))


def traces():
    """a current with phase m/6 goes with the right state of phase -m/6: vectors (0), planes 1/6 (1), plane 1/3 (2); half turns by difference"""
    size = {"unshifted": 22 + 66 + 2, "(3,1,1)": 22 + 72 + 12 + 2, "(3,3,3)": 22 + 216 + 12 + 2, "second": 252}
    for n in [*STORE, "second"]:
        r = load("second_Z6I-swap_0" if n == "second" else STORE[n])
        c = Counter()
        for a in ((0,) if r.get("N", 6) == 6 else (0, 6)):
            for (_, rr, _), k in r["spec"][a].items():
                for s in ((1,) if a == 0 else (1, -1)):                          # power 12 = conjugate of power 6
                    c[tuple(s * x for x in rr)] += k
        n0, n1, n2 = c[unit(0, 1)] + 2, [c[unit(i, s)] for i in (1, 2) for s in (1, -1)], [c[unit(3, s)] for s in (1, -1)]
        assert len(set(n1)) == 1 and len(set(n2)) == 1 and c[unit(0, 1)] == c[unit(0, -1)], (n1, n2)
        n3 = size[n] - n0 - 2 * n1[0] - 2 * n2[0]
        print(f"   {n}: currents + space {size[n]}; phases 0, 1/6, 1/3, 1/2: {n0}, 2 x {n1[0]}, 2 x {n2[0]}, {n3}; trace of g {n0 + n1[0] - n2[0] - n3} = 2 (space) + {n0 + n1[0] - n2[0] - n3 - 2} (charges)")


def matter():
    from a2_11_read import Reader
    from a2_11_read import show as name
    for n, f in (("(3,1,1)", STORE["(3,1,1)"]), ("(3,3,3) second writing", "second_Z6I-swap_0")):
        r = load(f)
        rd = Reader(r)
        print("  ", n, "|", rd.name(), "| factors", [(x, str(y)) for x, (_, y) in zip(rd.names, rd.factors, strict=True)])
        for a in (1, 7, 13) if r["N"] == 18 else (1,):
            st = rd.left.get(a, {})
            pay = Counter(str(p) for (_, rr, p), k in r["spec"].get(a, r["spec"].get(18 - a, {})).items() if abs(rr[0]) == F(1, 2))
            c = Counter()
            for (ch, _), k in st.items():
                c[ch] += k
            print(f"      power {a}: fermions of helicity +1/2: {sum(c.values())}, neutral {c[(0,) * rd.r]}, p^2/2 of the charges {dict(pay)}")
        tot = Counter()
        for a in (5, 11, 17) if r["N"] == 18 else (5,):
            for (ch, _), k in rd.left.get(a, {}).items():
                tot[ch] += k
        net = sum(max(0, k - tot[tuple(-x for x in q)]) for q, k in tot.items())
        print("      class of g^-1, helicity +1/2:", sum(tot.values()), "fields, net", net, "| neutral", tot[(0,) * rd.r], "|",
              " + ".join(f"{k} {name(w, rd)}" for (w, _), k in sorted(rd.decompose(tot).items(), reverse=True)))


def turns(N):
    """integral right turns of three planes, order N on vectors, angles in [0, 1/2]"""
    prim = {d: sorted(F(k, d) for k in range(1, d // 2 + 1) if gcd(k, d) == 1) for d in range(3, N + 1) if N % d == 0}
    for t in itertools.combinations_with_replacement([F(k, N) for k in range(N // 2 + 1)], 3):
        c = Counter(t)
        if np.lcm.reduce([x.denominator for x in t]) == N and all(len({c[p] for p in ps}) == 1 for ps in prim.values()):
            yield t


def orders():
    print("   N | cycles with lowest energy -1/N, one cycle of N | cycles in all | right turns with energy -1/N (S: keeps one supersymmetry) | their still directions")
    for N in (*range(1, 13), 14, 15, 23):
        div = [d for d in range(1, N + 1) if N % d == 0]
        sol = []

        def rec(i, left, e, got, div=div, N=N, sol=sol):
            if i < 0:
                if left == 0 and e == F(24, N) and got[0]:
                    sol.append(dict(zip(reversed(div), got, strict=True)))
                return
            for n in range(left // div[i] + 1):
                rec(i - 1, left - n * div[i], e + F(n, div[i]), [*got, n])
        rec(len(div) - 1, 24, F(0), [])
        rt = []
        for t in turns(N):
            if -F(1, 2) + sum(t) / 2 == -F(1, N):
                s = any((t[0] * a + t[1] * b + t[2]).denominator == 1 for a in (1, -1) for b in (1, -1))
                rt.append((" ".join(str(int(x * N)) for x in t) + f" /{N}" + (" S" if s else ""), 2 + 2 * t.count(0)))
        print(f"   {N} |", " or ".join(" ".join(f"{d}^{n}" for d, n in sorted(s.items()) if n) for s in sol) or "none", "|", [sum(s.values()) for s in sol], "|", rt or ("no integral turn of this order" if not list(turns(N)) else "none; energies " + str(sorted({str(-F(1, 2) + sum(t) / 2) for t in turns(N)}))))


if __name__ == "__main__":
    ALL = ("rotation", "vacua", "lists", "traces", "matter", "orders")
    for w in ALL if sys.argv[1:] == ["all"] else sys.argv[1:]:
        print("==", w)
        globals()[w]()
