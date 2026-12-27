# ruff: noqa: E501
r"""The zeros of m12_vacuum.py track: 90 digits, and what they give for matter (task sign-fix). 681DC3917E31 (M12), character 3.

certify LABELS MAP ZEROS POINTS.jsonl LINE OUT.jsonl        Newton with 90 digits for F = 0 and D = 0; every coefficient is moved (by about 1e-10 for the exact ones) onto the hidden invariants,
                                                            whose integer components are exact; V, terms of W by degree, ranks
matter  LABELS MAP FIELDS CERT.jsonl LINE VEVS DRAWS OUT.jsonl [BLOCK]    all mass matrices and Yukawa matrices with up to VEVS vevs: exact values of degree 3 and 4, one drawn number per invariant
                                                            above; Goldstone directions T v taken out; repeated after a random hidden rotation of the vevs (nothing may change)
"""

import json
import sys
import time
from collections import Counter, defaultdict

import m12_vacuum as mv
import mpmath as mp
import numpy as np
import real_w_map as rm
import wide2_chosen as w2


def onto(p, co):
    """The numbers r of every product of multiplets with co[t] = r . (invariants at t), and the largest move."""
    c, by = p.c, defaultdict(list)
    for t, f in enumerate(p.monomials()):
        by[tuple(sorted(c.comp[j][0] for j in f))].append((t, c.vector(list(f), True)))
    out, move = [mp.mpc(0)] * len(co), 0.0
    for lst in by.values():
        m = np.array([v / d for _, (v, d) in lst], float)
        r = np.linalg.lstsq(m, co[[t for t, _ in lst]], rcond=1e-10)[0]
        for t, (v, d) in lst:
            out[t] = mp.fsum(mp.mpc(complex(a)) * mp.mpf(float(b)) for a, b in zip(r, v, strict=True) if b) / d
            move = max(move, abs(complex(out[t]) - co[t]))
    return out, move


def many(p, co):
    from e62f_set_point import Many

    full = mv.full_of(p, co)

    class M(Many):
        def coef(self, f):
            return mp.mpf(0)

    m = M(full)
    m.co, move = onto(p, co)
    w2.exact_d(m)
    w2.System(full)  # registers itself for refine
    return full, m, move


def certify(labels, mapp, zf, points, line, out):
    r = json.loads(open(points, encoding="utf8").read().splitlines()[int(line)])
    p = mv.Plain(labels, r["deg"])
    tab = mv.Table(p, mapp, zf)
    co = tab.coefficients(np.array(r["u"]) * mv.SCALE ** (np.array(tab.deg) - 3.0) if "u" in r else tab.draw(r["draw"]))
    full, m, move = many(p, co)
    x = np.array([complex(*a) for a in r["x"]])
    t0 = time.time()
    z, cert = w2.certify_once(p, full, m, x)
    if not cert["true zero"]:
        z, cert = w2.certify_once(p, full, m, np.array([complex(a) for a in z]), w2.refine_mp)
    y = np.array([complex(a) for a in z])
    from e62f_set_point import broken

    a = np.sort(np.abs(y))
    h = w2.System(full).hess(y)
    res = {"draw": r["draw"], "deg": r["deg"], "start": r["start"], "coefficients moved by": move, "distance to the double precision point": float(np.abs(y - x).max()), **cert, "vevs: least, median, largest": [float(a[0]), float(np.median(a)), float(a[-1])],
           "on": int((a > 0).sum()), "rank of W''": mv.numrank(h, 1e-12), "orbit": mv.numrank(mv.orbit(full, y), 1e-12), "hidden generators broken, all of them": broken(full, y), "seconds": round(time.time() - t0),
           "x": {p.c.name[j]: [mp.nstr(mp.re(b), 60), mp.nstr(mp.im(b), 60)] for j, b in zip(p.c.v, z, strict=True)}}  # fmt: skip
    with open(out, "a", encoding="utf8") as h:
        h.write(json.dumps(res) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "x"}, indent=1), flush=True)


class Matter:
    """Mass and Yukawa monomials with at most TOP vevs, all even neutral fields on."""

    def __init__(self, labels, mapp, top):
        self.p = mv.Plain(labels, 4)
        self.c = c = self.p.c
        self.ex, self.top, self.st = rm.Exact(c, mapp), top, defaultdict(list)
        for j, t in enumerate(c.type):
            self.st[t].append(j)
        self.by, self.stat = defaultdict(list), Counter()

    def add(self, name, fields, top):
        """Block NAME over the lists FIELDS."""
        c = self.c
        for i in np.ndindex(tuple(map(len, fields))):
            f = [b[j] for b, j in zip(fields, i, strict=True)]
            if sum(c.phase[j] for j in f) % 2:
                continue
            for n in range(top + 1):
                for y in c.terms(f, n).astype(int):
                    g = [*f, *(c.v[q] for q in y)]
                    v = c.vector(g)
                    if v is not None and np.abs(v).max(initial=0) > 1e-9:
                        self.by[tuple(sorted(c.comp[j][0] for j in g))].append((name, i, y, g, v))

    def fix(self):
        """A basis of invariants for each product; exact values of degree 3 and 4 against its span."""
        self.rows = []
        for ids, lst in self.by.items():
            m = np.array([x[4] for x in lst])
            _, s, vt = np.linalg.svd(m, full_matrices=False)
            b = m @ vt[: int((s > 1e-9 * s[0]).sum())].T
            b = b / np.abs(b).max(0)
            val = None
            if len(ids) <= 4:
                val = np.array([self.ex.value(x[3]) or 0 for x in lst], complex)
                sol = np.linalg.lstsq(b, val, rcond=1e-10)[0]
                miss = float(np.abs(b @ sol - val).max())
                ch = [i for x in lst[:1] for i in Counter(self.c.comp[j][0] for j in x[3] if self.c.type[j] != "1").values()]
                self.stat[len(ids), "copies of one charged multiplet" if max(ch, default=0) > 1 else "no charged multiplet" if not ch else "all charged multiplets different", "outside the span" if miss > 1e-6 else "in the span, not zero" if np.abs(val).max() > 1e-9 else "exact zero"] += 1
            self.rows.append((len(ids), lst, b, val))

    def matrices(self, x, rng, shape, upto):
        """Matrices with at most UPTO vevs; one number per invariant above degree 4 (law C)."""
        out = {k: np.zeros(s, complex) for k, s in shape.items()}
        for k, lst, b, val in self.rows:
            z = np.exp(rng.uniform(np.log(1 / 8), 0, b.shape[1])) * rng.choice([-1, 1], b.shape[1]) * mv.SCALE ** (k - 3)
            w = val if val is not None else b @ z
            for (name, i, y, _, _), a in zip(lst, w, strict=True):
                if len(y) <= upto and a:
                    out[name][i] += a * np.prod(x[y])
        return out


def main(labels, mapp, fields, cert, line, vevs, draws, out, only=None):
    import m2_redo_sector as se
    from e62f_set_rules import bar

    r = json.loads(open(cert, encoding="utf8").read().splitlines()[int(line)])
    top = int(vevs)
    t0 = time.time()
    m = Matter(labels, mapp, top)
    c, p = m.c, m.p
    x = np.array([complex(float(r["x"][c.name[j]][0]), float(r["x"][c.name[j]][1])) for j in c.v])
    lists, blocks = {}, {}
    for t in m.st:
        for ph in (0, 1):
            f = [j for j in m.st[t] if c.phase[j] == ph]
            if f:
                lists[t, ph] = f
    # an unmatched type is its own conjugate (triplets, octets) or has no partner in the list
    for (t, ph), f in lists.items():
        b = bar(t)
        if t == "1" or (b, ph) not in lists or b < t:
            if t != "1" and (b, ph) not in lists:
                print("no partner:", t, ph, len(f), flush=True)
            continue
        blocks[f"{t}-{b} {ph}"] = ((t, ph), (b, ph))
    # the character is matter parity times (-1)^(2 T): light quark and lepton doublets have phase 0, Higgs doublets phase 1
    yuk = {"up": (("Q", 0), ("u", 1), ("H", 1)), "down": (("Q", 0), ("d", 1), ("L", 1)), "lepton": (("L", 0), ("e", 1), ("L", 1)), "neutrino Dirac": (("L", 0), ("1", 1), ("H", 1))}
    if only:
        blocks, yuk = {only: blocks[only]}, {}
    print({k: [len(lists[a]) for a in v] for k, v in {**blocks, **yuk}.items() if all(a in lists for a in v)}, flush=True)
    shape = {}
    for k, v in {**blocks, **{k: v for k, v in yuk.items() if all(a in lists for a in v)}}.items():
        shape[k] = tuple(len(lists[a]) for a in v)
        m.add(k, [lists[a] for a in v], top if len(v) == 2 else max(1, top - 1))
        print(k, shape[k], f"{time.time() - t0:.0f} s", flush=True)
    odd = lists.get(("1", 1), []) if not only else []
    m.add("Majorana", [odd, odd], min(top, 4))
    shape["Majorana"] = (len(odd),) * 2
    m.fix()
    print("monomials", sum(map(len, m.by.values())), "exact values against the invariants:", dict(m.stat), f"{time.time() - t0:.0f} s", flush=True)
    gs, _ = se.generators(fields)
    full = mv.full_of(p, np.zeros(len(p.ex)))
    tur = np.random.default_rng(99)
    n = len(full.gen)
    herm = sum(a * g for a, g in zip(tur.normal(size=n), full.gen, strict=True))
    w, u = np.linalg.eigh((herm + herm.T.conj()) / 2)
    rot = (u * np.exp(1j * w)) @ u.conj().T
    gold = {k: se.basis(se.gold(p, m.ex, x, gs, f)) for k, f in lists.items()}
    ano = {k: se.basis(se.gold(p, m.ex, rot @ x, gs, f)) for k, f in lists.items()}
    print("Goldstone directions by type and parity", {f"{k[0]} {k[1]}": len(g) for k, g in gold.items() if len(g)}, flush=True)
    sv = lambda a: np.linalg.svd(a, compute_uv=False) if min(a.shape) else np.zeros(0)  # noqa: E731

    def cut(a, gr, gc):
        return se.cut(se.cut(a, gc).T, gr).T

    for d in range(int(draws)):
        for upto in range(1, top + 1):
            res = {"point": [r["draw"], r["start"]], "matter draw": d, "vevs up to": upto, "pairs": {}}
            a, b = (m.matrices(y, np.random.default_rng(d), shape, upto) for y in (x, rot @ x))
            worst = 0.0
            for k, (i, j) in blocks.items():
                s, q = sv(cut(a[k], gold[i], gold[j])), sv(cut(b[k], ano[i], ano[j]))
                want = min(len(lists[i]) - len(gold[i]), len(lists[j]) - len(gold[j]))
                rank = int((s > 1e-9 * max(s[0], 1e-300)).sum())
                worst = max(worst, float(np.abs(s - q).max() / max(s[0], 1e-300)))
                lone = max(float(np.abs(a[k] @ gold[j].T).max(initial=0)), float(np.abs(gold[i] @ a[k]).max(initial=0)))
                res["pairs"][k] = {"size": list(shape[k]), "eaten": [len(gold[i]), len(gold[j])], "chiral excess": [len(lists[i]) - len(gold[i]) - rank, len(lists[j]) - len(gold[j]) - rank], "rank": rank, "of": want, "singular values": [float(f"{t:.3g}") for t in s[:want]], "block on Goldstones": lone}
            # Higgs pair: null directions of H L with phase 1
            k = next((k for k, v in blocks.items() if set(v) == {("H", 1), ("L", 1)}), None)
            if k:
                hl = cut(a[k], gold[blocks[k][0]], gold[blocks[k][1]])
                if blocks[k][0][0] == "L":
                    hl = hl.T
                u_, s, vh = np.linalg.svd(hl)
                res["Higgs pair (lightest)"] = float(s[-1])
                hu, hd = u_[:, -1].conj(), vh[-1].conj()
                if only:
                    k = None
            if k:
                gl = {t: gold[t] for t in gold}
                light = {}
                for t, ph in (("Q", 0), ("u", 1), ("d", 1), ("L", 0), ("e", 1)):  # light states: null space of the mass matrix outside the Goldstones
                    nm = next((q for q, v in blocks.items() if (t, ph) in v), None)
                    if nm is None:
                        light[t] = np.eye(len(lists[t, ph]))
                        continue
                    z = a[nm] if blocks[nm][0] == (t, ph) else a[nm].T
                    zz = np.vstack([z.T, gl[t, ph].conj() * max(1.0, np.abs(z).max())]) if len(gl[t, ph]) else z.T
                    _, ss, vv = np.linalg.svd(zz)
                    light[t] = vv[int((ss > 1e-9 * ss[0]).sum()) :].conj()
                res["light"] = {t: len(v) for t, v in light.items()}
                for q, (l1, l2, h) in {"up": ("Q", "u", hu), "down": ("Q", "d", hd), "lepton": ("L", "e", hd)}.items():
                    y = light[l1] @ (a[q] @ h) @ light[l2].T
                    res[q] = [float(f"{t:.3g}") for t in sv(y)]
            if len(odd):
                s = sv(cut(a["Majorana"] + a["Majorana"].T, gold["1", 1], gold["1", 1]))
                res["Majorana rank"] = [int((s > 1e-9 * max(s.max(initial=0), 1e-300)).sum()), len(odd) - len(gold["1", 1])]
            res["singular values change under a hidden rotation by"] = worst
            with open(out, "a", encoding="utf8") as h:
                h.write(json.dumps(res) + "\n")
            print(json.dumps({**res, "pairs": {k: [v["rank"], v["of"], v["chiral excess"], v["singular values"][-3:], f"{v['block on Goldstones']:.1e}"] for k, v in res["pairs"].items()}}), flush=True)


if __name__ == "__main__":
    {"certify": certify, "matter": main}[sys.argv[1]](*sys.argv[2:])
