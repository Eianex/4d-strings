"""Which shifts delta of h = sigma (-1)^F e(p.delta) give standard charges and separate factors.

Gauge group. Every root b of a level-2 SU(3) comes from two level-1 currents exchanged by theta:
J_b(+) with theta = 1 and J_b(-) with theta = -1. sigma-hat acts on both with the same sign, h too
up to that sign, and exactly one of them is h-even. So b is either a gauge boson or a scalar of
the right plane 3 (an exactly marginal operator, see e6_frozen_cubic.py). `phases` lists the h-even
currents with their theta phase and `pattern` the unbroken roots of each factor. A separate SU(2) of
level 2 therefore always leaves at least two charged moduli.

`Design`   classes of the shifts under the Weyl group of the gauge group. It acts on h_theta + delta
           (u = theta h is a pure shift on the h-even currents), not on delta alone.
`rules`    F vectors with F^2 = 4 (k_Y/k_2 = 5/3 at levels 2, 2) allowed by delta (R6052).
`content`  three-family readings of the massless fermions of verify_frozen_hamiltonian.py.

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python .../e6_frozen_design.py ORB.pkl [--classes]
     [--model BITS S] [--minutes T]
ORB: pickle of the orbifold with the keys of e6_no_susy_orbits.setup. --minutes T: spectra of the
classes with an allowed F and two unbroken SU(3), in random order, for T minutes. Without arguments
after the options: `report` of ../data/e6_frozen_design.json (exact charges, seconds).
"""

import argparse
import itertools
import json
import random
import time
from collections import Counter
from pathlib import Path

import e6_charge_rule as cr
import numpy as np
import verify_frozen_hamiltonian as v

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_frozen_design.json"


class Design:
    def __init__(self, path):
        self.st = st = cr.Start(path)
        self.gi, self.g = st.gi, st.g
        m = v.FrozenModel(st.orb, [0] * 14)
        p, l2, _ = m.momenta_of((0, 0), np.zeros(28), 2., 0.)
        p = p[abs(l2 - 2) < 1e-6]
        flat = abs(p @ m.nproj).max(1) < 1e-6
        ph = np.round(6 * (p @ m.g @ m.h)).astype(int) % 6
        q = np.round(p @ m.g @ m.ib.T).astype(int)
        tab = {tuple(a): (bool(f), int(t)) for a, f, t in zip(q, flat, ph, strict=True)}
        self.q = np.array(list(tab))
        self.flat, self.t = (np.array(x) for x in zip(*tab.values(), strict=True))
        self.all_rules = st.rules(None)
        self.sets = [{tuple(np.round(r).astype(int)) for r in f} for f in st.roots]

    def phases(self, d):
        """(charges of the h-even currents, theta phase in sixths)."""
        x = self.q @ np.array(d)
        keep = ~self.flat | (x % 2 == 0)
        return self.q[keep], np.where(self.flat, self.t, (self.t + 3 * x) % 6)[keep]

    def gauge(self, d):
        q, t = self.phases(d)
        return q[t == 0]

    def scalars3(self, d):
        """Number of charged currents that are scalars of the plane 3."""
        return int((self.phases(d)[1] == 3).sum())

    def pattern(self, d):
        r = {tuple(x) for x in self.gauge(d)}
        return tuple(len(r & s) for s in self.sets)

    def classes(self, shifts):
        """Classes under the Weyl group acting on h_theta + delta."""
        h, gi = self.st.h, self.gi
        todo, out = {tuple(map(int, d)) for d in shifts}, []
        while todo:
            c = [todo.pop()]
            for d in c:
                y = h + np.array(d) / 2
                for r in itertools.chain(*self.st.simple):
                    z = 2 * (y - 2 * (y @ r) / (r @ gi @ r) * (r @ gi) - h)
                    e = tuple(int(x) % 2 for x in np.round(z))
                    assert abs(z - np.round(z)).max() < 1e-6
                    if e in todo:
                        todo.remove(e)
                        c.append(e)
            out.append(sorted(c))
        return sorted(out)

    def rules(self, d):
        """[(F, colour factor, weak factor, weak root, separate factors)]."""
        roots = self.gauge(d)
        have, out = {tuple(r) for r in roots}, []
        for f, c, w, r in self.all_rules:
            need = [tuple(np.round(s).astype(int)) for s in (*self.st.simple[c], r)]
            if round(float(f @ self.g @ np.array(d))) % 2 or not all(s in have for s in need):
                continue
            y = f - self.st.colour_part(f, c) - self.gi @ r
            alone = (abs(roots @ self.gi @ r) > 1e-6).sum() == 2 and abs(roots @ y).max() < 1e-6
            out.append((f, c, w, r, bool(alone)))
        return out

    def readings(self, weyl, d):
        """Rules with three net families and nothing else chiral, with their multiplets."""
        out = []
        for f, c, w, r, alone in self.rules(d):
            ct = self.st.content(weyl, (f, c, w, r))[0]
            net = {k: n - ct.get((k[1], k[0], k[2], -k[3]), 0) for k, n in ct.items()}
            if {k: n for k, n in net.items() if n > 0} == dict.fromkeys(cr.FAMILY, 3):
                y = f - self.st.colour_part(f, c) - self.gi @ r
                out.append({"F": f, "colour": c, "weak": w, "root": r, "6Y": 6 * y,
                            "separate": alone, "content": ct})
        return out

    def compute(self, d, s):
        """Massless states, or None with a tachyon."""
        m = v.FrozenModel(self.st.orb, d, s)
        sectors = itertools.product(range(4), (0, 1))
        if any(m.states(b, al, below=True)[0] for b, al in sectors):
            return None
        st, _ = m.run()
        w, sc, ve = v.weyl(st, -3), v.table(st, 0), v.table(st, 1)
        return {"weyl": w, "scalars": sc, "vectors": ve, "neutral": sc[(0,) * 14],
                "net": sc.total() + ve.total() + 4 - 2 * w.total()}


def show(design, d, s, x):
    print("".join(map(str, d)), "s", s, "unbroken roots", design.pattern(d), "plane-3 scalars",
          design.scalars3(d), "Weyl", x["weyl"].total(), "scalars", x["scalars"].total(),
          "neutral", x["neutral"], "N_b - N_f", x["net"],
          "three families (separate):",
          sorted({(r["colour"], r["weak"], r["separate"]) for r in design.readings(x["weyl"], d)}),
          flush=True)


def report():
    raw = json.loads(DATA.read_text())
    gi = np.rint(6 * np.array(raw["ginv"])).astype(int)
    for m in raw["models"]:
        out = charges(m, gi, raw["h"])
        print(m["orbit"], m["d"], out)


def charges(m, gi, h):
    """Exact checks of verify_frozen_charges.py for a model of orbit 0."""
    import verify_frozen_charges as vc
    old, vc.H = vc.H, [vc.Fr(x) for x in h]
    try:
        return vc.check(m, gi)
    finally:
        vc.H = old


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit", nargs="?")
    ap.add_argument("--classes", action="store_true")
    ap.add_argument("--model", nargs=2)
    ap.add_argument("--minutes", type=float, default=0)
    args = ap.parse_args()
    if not args.orbit:
        report()
        return
    design = Design(args.orbit)
    if args.model:
        d, s = [int(x) for x in args.model[0]], int(args.model[1])
        x = design.compute(d, s)
        print("tachyon") if x is None else show(design, d, s, x)
    if not (args.classes or args.minutes):
        return
    import e6_frozen_moduli as fm
    c = fm.Classes(fm.Setup(design.st.orb))
    kind = {tuple(map(int, c.d[j])): c.kind[k] for k, js in c.members.items() for j in js}
    cls = design.classes(kind)
    print("shifts", len(kind), "classes", len(cls))
    print("(candidates in h, moduli back in h), pattern: classes")
    for k, n in sorted(Counter((kind[x[0]], design.pattern(x[0])) for x in cls).items()):
        print("  ", k, n)
    todo = [x[0] for x in cls if not kind[x[0]][1] and design.pattern(x[0]).count(6) >= 2
            and design.rules(x[0])]
    random.Random(5).shuffle(todo)
    end = time.time() + 60 * args.minutes
    for n, d in enumerate(todo):
        if time.time() > end:
            print("computed", n, "of", len(todo))
            break
        for s in (1, -1):
            x = design.compute(d, s)
            if x:
                show(design, d, s, x)


if __name__ == "__main__":
    main()
