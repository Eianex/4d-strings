"""The N = 0 model with three net families and tachyons (task sixa-exchange), from the exact engine.

Reads "two extra shifts of order 2" / "three families" of data/e6_sixa.json: right twist Z6-I times
(-1)^F, two order-2 shifts. Prints the gauge factors that hold colour and the weak force, roots with
hypercharge outside the Standard Model, the left-handed fermions by sector as highest weights
((colour labels, 2 T), 6 Y) counted with the weights of the hidden groups, the net content, and the
charges and mass of the tachyons (exponent below the massless value 1/12).
Needs the files named in e6_sixa_shifts.py. Run: python FILE      (2 minutes)
"""

import json
from collections import Counter, defaultdict
from pathlib import Path

import e6_next_class as nc
import e6_sixa_second as sec
import e6_z6i_scan as s
import numpy as np
import sympy as sy
import verify_sixa_frames as vf

from strings4d import front_a3 as fa

DATA = Path(__file__).parents[1] / "data/e6_sixa.json"
KIND = "Z6-I F"


def tachyon_states(orb):
    """{(sector, charge, other exponents): number} after the projection, as in fa.tachyons."""
    out = {}
    for a in range(orb.N):
        acc = defaultdict(complex)
        for b in range(orb.N):
            for key, c in orb.expand(a, b, below=True).items():
                acc[key] += c / orb.N
        out |= {(a, key): round(abs(c.real)) for key, c in acc.items() if abs(c) > .5}
    return out


def main():
    x = json.loads(DATA.read_text())["two extra shifts of order 2"]["three families"]
    h, d1, d2 = (np.array(x[k]) / 216 for k in ("216 h", "216 d1", "216 d2"))
    sp = s.space(x["case"])
    lat = sec.Lattice2(sp, d1, d2)
    r = s.unbroken(lat, h)
    r = r[np.abs(r).max(1) > 1e-9]
    vf.register(KIND)
    m = nc.model(x["case"], KIND)
    one = nc.Quotient(m, d1)
    one.action = m.action
    o = nc.orbifold(nc.Quotient(one, d2), [sy.Rational(y, 216) for y in x["216 h"]], KIND)
    spec = fa.spectrum(o)
    rd = nc.Reading(o, spec)

    def euclid(c):
        return s.euclid(s.proj(np.array([float(t) for t in c]) @ rd.gi @ rd.base))[0]
    net = {c: n for c, n in rd.net.items()}
    q, n = np.array([euclid(c) for c in net]), np.array(list(net.values()), float)
    famb, feu = lat.f_vectors()
    fh = famb @ s.G24 @ h
    tach = tachyon_states(o)
    for w in s.frames(r, feu[np.abs(fh - np.round(fh)) < 1e-6]):
        sm, only = s.is_exact(con := dict(s.canon(s.reading(q, n, w))))
        if not only or {abs(t) for t in sm} != {3}:
            continue
        a, b, t, f = w
        y = f - (4 * a + 2 * b) / 3 - t

        def label(p, a=a, b=b, t=t, f=f):
            lab = tuple(round(float(2 * p @ z)) for z in (a, b, t))
            return lab, round(float(6 * p @ f)) - 4 * lab[0] - 2 * lab[1] - 3 * lab[2]
        print("factors", [(f"{s.label(*c[:2])}_{c[2]}",
                           [k for k, z in (("colour", a), ("weak", t))
                            if np.abs(c[3] - z).max(1).min() < 1e-5],
                           "roots with Y:", int((np.abs(c[3] @ y) > 1e-5).sum()))
                          for c in s.components(r)], "| Y^2", round(float(y @ y), 5))
        print("net", {str(k): v for k, v in con.items()})
        out = defaultdict(Counter)
        for c, v in rd.left.items():
            lab, six = label(euclid(c))
            for k, num in v.items():
                if min(lab) >= 0:
                    out[k][lab, six] += num
        for k, v in sorted(out.items()):
            print("theta^", k, {str(i): j for i, j in sorted(v.items())})
        c = Counter()
        for (k, key), num in tach.items():
            charge = next(z for z in key if isinstance(z, tuple) and len(z) == len(next(iter(net))))
            c[(k, str(label(euclid(charge))), str([z for z in key if z is not charge]))] += num
        print("tachyons", *c.items(), sep="\n  ")
        return


if __name__ == "__main__":
    main()
