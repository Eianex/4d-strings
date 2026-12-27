"""S5c, point 3: masses of all the families and the triplet exchange that decays the proton.

Every coupling with at most two vevs, and the pair masses with three, is computed at the torus (the
integrals of e6_large_torus_s5c, e6_down_leptons_s5c, e6_six_couplings). The rest have a
random phase and size c^n x (0.6 to 1.4) for n vevs, c = growth per vev; the sizes of c seen in
the computed ones are printed. The vevs are the ones of s5c-joint ("old") or of s5c_point3_vacuum.
`couplings`  the computed couplings, saved in data/s5c_point3_families.json
`higgs`      size of mu
`draw`       distributions of the Yukawas over the draws, with the light d^c, L and H_d that the
             mass matrices leave.
Units: couplings of canonical fields; masses in 1/sqrt(alpha').
Run: python FILE couplings TORUS.pkl | draw | higgs
"""

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
OUT = DATA / "s5c_point3_families.json"
PI, G = math.pi, 1.35
Q, U, E = (128, 132, 198), (146, 155, 157), (193, 200, 201)
DO, HO = (49, 52, 55, 80, 88, 91, 171), (16, 24, 26, 29, 31, 33, 118)
HD = (40, 42, 44, 204)
BLOCKS = {"D even": ((20, 22, 61), (66, 69, 72)), "D odd": ((134, 150, 152, 174), DO),
          "H even": ((47, 83, 85), HD), "H odd": ((140, 142, 203, 167), HO)}


def setup():
    import e6_s5c_decision as sd
    ver = json.loads((DATA / "e6_s5c_joint.json").read_text())["candidate 3"]
    on = ver["verdict"]["supports"]
    return sd, ver, on, sd.Vevs(sd.T, sd.S[on], 5)


def monomials(sd, vevs, off, top):
    return [m for d in range(1, top + 1) for m in vevs.terms(off, d)
            if not sd.vanishes((*off, *m))]


def entries():
    """All the products needed: name of the matrix, position, fields."""
    for name, (a, b) in BLOCKS.items():
        for (i, x), (j, y) in itertools.product(enumerate(a), enumerate(b)):
            yield name, (i, j), (x, y)
    for (k, h), (i, x) in itertools.product(enumerate(HD), enumerate(Q)):
        for j, y in enumerate(DO):
            yield "down", (k, i, j), (x, y, h)
    for (k, h), (i, x) in itertools.product(enumerate(HD), enumerate(E)):
        for j, y in enumerate(HO):
            yield "lepton", (k, i, j), (x, y + 1, h)
    for (k, d), (i, x) in itertools.product(enumerate((66, 69, 72)), enumerate(Q)):
        for j, y in enumerate(HO):
            yield "Q L D'", (k, i, j), (x, y, d)
    for (k, d), (i, x) in itertools.product(enumerate((66, 69, 72)), enumerate(U)):
        for j, y in enumerate(DO):
            yield "u d D'", (k, i, j), (x, y - 1, d + 1)


def couplings(path):
    import e6_charm_s5c as cc
    import e6_down_leptons_s5c as dl
    import e6_large_torus_s5c as lt
    import e6_six_couplings as six
    sd, ver, on, vevs = setup()
    fam = six.Family(path)
    z = np.array(ver["z"][0]) + 1j * np.array(ver["z"][1])
    p, t, out = lt.boost(cc.boost(z)), fam.t, {}
    for name, _, ids in entries():
        most = 2 if name == "down" or name == "lepton" else 3 if len(ids) == 2 else 1
        for m in monomials(sd, vevs, ids, most):
            key = " ".join(map(str, sorted((*ids, *map(int, m)))))
            if key in out:
                continue
            try:
                if len(ids) + len(m) == 4:
                    v = G**2 * abs(lt.Four(t, [*ids, *m]).value(p)) / 2 / PI
                elif len(ids) == 3:
                    v = G**3 * abs(dl.Coupling(t, (*ids, *m)).value(p)[0]) / 4 / PI**2
                else:
                    o = sorted((*ids, *m), key=lambda i: t.f[i].a % 2 == 0)
                    v = G**3 * abs(six.Plane2(t, [*o[:2], o[4], *o[2:4]])(z)) / 4 / PI**2
            except (AssertionError, IndexError, ValueError, TypeError, StopIteration) as err:
                print("not computed", name, key, repr(err)[:50], flush=True)
                v = None
            out[key] = v and float(f"{v:.5g}")
            print(name, ids, [sd.INV[int(i)] for i in m], out[key], flush=True)
    return out


def matrices(table, x, c, rng, top=6):
    """x: {field: complex vev}. All the matrices for one draw."""
    sd, _, _, vevs = STATE
    out = {k: np.zeros((len(a), len(b)), complex) for k, (a, b) in BLOCKS.items()}
    for k in ("down", "lepton"):
        out[k] = np.zeros((4, 3, 7), complex)
    for k in ("Q L D'", "u d D'"):
        out[k] = np.zeros((3, 3, 7), complex)
    seen = {}
    for name, at, ids in entries():
        if (name, at) not in MONO:
            MONO[name, at] = monomials(sd, vevs, ids, {"Q L D'": 1, "u d D'": 1, "down": 5,
                                                       "lepton": 5}.get(name, top))
        for m in MONO[name, at]:
            key = " ".join(map(str, sorted((*ids, *map(int, m)))))
            if key not in seen:
                v = table.get(key)
                seen[key] = (c**len(m) * rng.uniform(.6, 1.4) if v is None else v) * np.exp(
                    2j * PI * rng.random())
            out[name][at] += seen[key] * np.prod([x[int(i)] for i in m])
    return out


MONO, STATE = {}, None


def light(m, n):
    return np.linalg.svd(m)[2][n:].conj()


def draw(vevs, phases, y_t, c, n=60, seed=1):
    sd, _, on, _ = STATE
    table = json.loads(OUT.read_text())["couplings"]
    x = {int(sd.S[i]): v * np.exp(1j * p) for i, v, p in zip(on, vevs, phases, strict=True)}
    rng, rows = np.random.default_rng(seed), []
    for _ in range(n):
        m = matrices(table, x, c, rng)
        h, d, el = light(m["H even"], 3)[0], light(m["D odd"], 4), light(m["H odd"], 4)
        yd = np.tensordot(h, m["down"], 1) @ d.T
        ye = np.tensordot(h, m["lepton"], 1) @ el.T
        b, tau = np.linalg.svd(yd)[1], np.linalg.svd(ye)[1]
        only = abs(m["down"][3, 1, 6]), abs(m["lepton"][3, 2, 6])
        pairs = [np.linalg.svd(m[k])[1][-1] for k in BLOCKS]
        # (Q L)(u^c d^c)^* by the scalars D' of mass^2 M^+ M
        inv = np.linalg.inv(m["D even"].conj().T @ m["D even"])
        ql, ud = m["Q L D'"] @ el.T, m["u d D'"] @ d.T
        amp = np.einsum("kqa,kl,lub->qaub", ql, inv, ud.conj())
        rows.append([b[0] / y_t, b[1] / b[0], tau[0] / y_t, tau[1] / tau[0], only[0] / y_t,
                     only[1] / y_t, *abs(h[:3]), *pairs, abs(amp).max(), abs(amp[:, :, 0]).max(),
                     abs(amp[(0, 2), :, 0]).max()])
    return np.array(rows)


def higgs(vevs, c, n=200):
    """Pairs in the block (47, 83, 85, 104) x H_d: the least mass is mu. Units 1/sqrt(alpha')."""
    sd, _, on, _ = STATE
    table = json.loads(OUT.read_text())["couplings"]
    v, x = sd.Vevs(sd.T, sd.S[on], 7), {int(sd.S[i]): y for i, y in zip(on, vevs, strict=True)}
    mono = {(i, j): [m for d in range(1, 15 if a == 104 else 7) for m in v.terms((a, b), d)
                     if not sd.vanishes((a, b, *m))]
            for i, a in enumerate((47, 83, 85, 104)) for j, b in enumerate(HD)}
    print("fewest vevs", [[min(map(len, mono[i, j]), default=None) for j in range(4)]
                          for i in range(4)])
    rng, out = np.random.default_rng(3), []
    for _ in range(n):
        m = np.zeros((4, 4), complex)
        for (i, j), ms in mono.items():
            for k in ms:
                f = " ".join(map(str, sorted(((47, 83, 85, 104)[i], HD[j], *map(int, k)))))
                a = table.get(f)
                a = c**len(k) * rng.uniform(.6, 1.4) if a is None else a
                m[i, j] += a * np.exp(2j * PI * rng.random()) * np.prod([x[int(y)] for y in k])
        a = np.linalg.svd(m[:3])[1]
        out.append([abs(np.linalg.det(m)) / a.prod(), a[-1]])
    return np.array(out) * G * 1.22e18


NAMES = ("b/t", "s/b", "tau/t", "mu/tau", "b/t, order 2 alone", "tau/t, order 2 alone",
         "H_d in 40", "42", "44", "lightest D even", "D odd", "H even", "H odd",
         "Q L u d", "with u146", "with u146 and Q128, Q198")


def main(args):
    global STATE
    if args[0] == "couplings":
        old = {"couplings": couplings(args[1])}
        OUT.write_text(json.dumps(old, indent=0) + "\n")
        return
    STATE = setup()
    v = STATE[1]["verdict"]
    if args[0] == "higgs":
        for c in (1., 1.3, 2., 2.5, 3.):
            mu, heavy = np.quantile(higgs(v["vevs"], c), (.1, .5, .9), axis=0).T
            print(f"growth {c}: mu (GeV)", mu, "next pair", heavy)
        return
    for c in (1., 1.3, 2., 2.5):
        r = draw(v["vevs"], v["phases"], .39, c)
        ok = (r[:, 0] < .089) & (r[:, 2] < .145) & (r[:, 0] > .0055) & (r[:, 2] > .0088)
        print(f"growth per vev {c}: bottom and tau in their windows in {ok.mean():.0%}")
        for k, x in zip(NAMES, r.T, strict=True):
            print(f"   {k:28s}", *(f"{q:.2e}" for q in np.quantile(x, (.1, .5, .9))))


if __name__ == "__main__":
    main(sys.argv[1:])
