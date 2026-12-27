"""Selection rules of P2 and P3: Yukawas, masses of the extra pairs, gauge U(1) left, proton.

Labels: DIR/TAG/model_p_rows.pkl (e6_models_p23.py DIR TAG labels), kept only for the states of the
valley, and stored in data/e6_models_p23.json; without DIR the stored ones are used. Names of the
Standard Model fields: the net families are left-handed after a conjugation of colour and Y.
Vevs: phi, the neutral field of charge -Tr q/12; phi + the neutral fields of the weak SU(3)
triplets, which break it; all the neutral chiral fields in a D-flat direction with the
Fayet-Iliopoulos term. Everything is a necessary condition; no amplitude is computed.

    python e6_models_p23_rules.py store DIR | rules | chars TAG N ... | search TAG OP SEC
"""

import itertools
import json
import pickle
import sys
from collections import Counter
from pathlib import Path

import e6_model_p as mp
import e6_models_p23 as p23
import e6_region_masses as em
import e6_valley_p_proton as vp
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_models_p23.json"


def read():
    return json.loads(DATA.read_text()) if DATA.exists() else {}


def store(folder):
    out = read()
    for tag in ("P2", "P3"):
        c, w = p23.get(folder, tag)
        lab = pickle.loads((Path(folder) / p23.TAGS[tag] / "model_p_rows.pkl").read_bytes())
        m = c.model(w["valley"])
        alive = Counter()
        for a, al in itertools.product(range(4), (0, 1)):
            for (q, r), n in m.states(a, al).items():
                alive[a, al, -round(r[0] / 3), *map(int, q)] += n

        def key(r):
            return (r[0], r[1], int(2 * em.Fr(r[3].split()[0])),
                    *(int(6 * em.Fr(x)) for x in r[2].split()))
        rows = [r for r in lab["rows"] if key(r) in alive and (r[0], r[1]) != (0, 0)]
        # (0, 0): a massless state has p_R = 0, so its label is the H-momentum of the enumeration
        assert all(r[4] == "0 0 0 0 0 0" for r in lab["rows"] if (r[0], r[1]) == (0, 0))
        rows += [[0, 0, " ".join(str(em.Fr(int(x), 6)) for x in q),
                  " ".join(str(em.Fr(-int(x), 6)) for x in r), "0 0 0 0 0 0", n]
                 for (q, r), n in m.states(0, 0).items()]
        got = Counter()
        for r in rows:
            got[key(r)] += r[5]
        lost = {k: (n, got[k]) for k, n in alive.items() if got[k] != n}
        print(tag, "states at the valley", sum(alive.values()), "with label", sum(got.values()),
              "different", lost)
        big, a, b, weak = (np.array(x) for x in c.sm)
        x = [np.linalg.solve(c.gi, y) / 2 for y in (a, b, weak)]
        s = -1
        out[tag] = {"rows": rows, "gi": c.gi.tolist(), "colour": [(s * x[0]).tolist(),
                    (s * x[1]).tolist()], "weak": x[2].tolist(), "without label": len(lost),
                    "y6": (s * (6 * big - 2 * (a + 2 * b) - 3 * weak)).tolist(),
                    "roots": [list(k[3:]) for k in alive if abs(k[2]) == 2 and any(k[3:])],
                    "plane": [[str(z) for z in r] for r in
                              (w["valley"] * c.nb.T * (c.nb * c.nb.T).inv()).tolist()]}
    DATA.write_text(json.dumps(out, separators=(",", ":")).replace("],[", "],\n[") + "\n")


def model(tag):
    r = read()[tag]
    m = em.Model(tag, r["rows"], np.array(r["gi"]), np.array(r["colour"]), np.array(r["weak"]),
                 np.array(r["y6"]), None, False)
    m.roots = np.array(r["roots"]) / 6
    return m


def need(m):
    return {k: len(m.f[k + "b"]) for k in ("Q", "u", "d", "L", "e") if m.f[k + "b"]}


def phi(m):
    return [i for i in m.neutral if np.allclose(m.S[i]["q"], -m.trace / 12)]


def yukawas(m, on):
    return {k: em.rank(m.some_order(m.f[a], m.f[b], on, h), m.f[a], m.f[b])
            for k, (a, b, h) in m.higgs.items()}


def first(m, on):
    """Ranks with exactly none, one, up to two vevs of `on`."""
    out, on = {}, sorted(on)
    for k, (a, b, h) in m.higgs.items():
        a, b = m.f[a], m.f[b]
        x, y = m.cubic(a, b, set(h)), m.quartic(a, b, on, h)
        out[k] = [em.rank(x, a, b), em.rank({**x, **y}, a, b)]
    for k in need(m):
        a, b = m.f[k], m.f[k + "b"]
        x, y = m.cubic(a, b, set(on)), m.quartic(a, b, on, on)
        out[k + " pairs"] = [em.rank(x, a, b), em.rank({**x, **y}, a, b)]
    return out


def triplet(m):
    """Neutral chiral fields that break the weak SU(3): not orthogonal to its roots."""
    weak = m.S[m.hu[0]]["q"] * 0 + np.array(read()[m.name]["weak"])
    fac, todo = [weak], [weak]
    while todo:
        x = todo.pop()
        for r in m.roots:
            if abs(x @ m.gi @ r) > 1e-6 and not any(np.allclose(r, y) for y in fac):
                fac.append(r)
                todo.append(r)
    fac = np.array(fac)
    return fac, {i for i in m.neutral if np.abs(fac @ m.gi @ m.S[i]["q"]).max() > 1e-6}


def left(m, on):
    """Dimension of the U(1)s of the 14 charges that the vevs keep, without the Cartans of colour
    and weak SU(2)."""
    q = np.array([m.S[i]["q"] for i in on])
    return 14 - 3 - (np.linalg.matrix_rank(q, 1e-6) if len(q) else 0)


def rules():
    out = {}
    for tag in ("P2", "P3"):
        m = model(tag)
        v = em.Vacuum(m, need(m), bulk=True)
        p, (fac, brk) = phi(m), triplet(m)
        p = [i for i in p if i in v.fields]
        assert len(p) == 1
        print(tag, "fermions", {k: len(x) for k, x in m.f.items() if x}, "| extra pairs", need(m))
        print("  neutral chiral fields", len(v.fields), "phi", m.S[p[0]]["k"], "weak factor",
              len(fac), "roots; chiral fields that break it",
              dict(Counter(m.S[i]["k"] for i in v.fields if i in brk)))
        print("  cubic scalar couplings allowed", dict(m.trilinears()))
        flat = em.flat_fields(m, v.fields, 1)
        print("  neutral fields in a D-flat direction with the anomalous term", len(flat))
        sets = {"none": [], "phi": p, "phi + breakers": p + [i for i in v.fields if i in brk],
                "all D-flat": flat}
        for k in sorted({m.S[i]["k"] for i in v.fields}):
            s = em.flat_fields(m, p + [i for i in v.fields if m.S[i]["k"] == k], 1)
            sets[f"D-flat, phi and sector {k}"] = s
        for name, s in sets.items():
            on = mp.closed(m, s)
            row = {"vevs": len(s), "U(1) left (with Y)": left(m, s),
                   "weak SU(3) broken": bool(set(s) & brk),
                   "Yukawas any order": yukawas(m, on), "pairs any order": {
                       k: em.rank(m.some_order(m.f[k], m.f[k + "b"], on), m.f[k], m.f[k + "b"])
                       for k in need(m)}, "0 and 1 vev; 1 and 2 vevs": first(m, on),
                   "proton": em.proton_some_order(m, on)}
            out.setdefault(tag, {})[name] = row
            print("  ", name, json.dumps(row, default=int), flush=True)
    return out


def labels(tag):
    m = model(tag)
    mp.model, mp.NEED, vp.PAIRS = (lambda _: m), need(m), tuple(need(m))
    g = vp.Labels()
    print(tag, "neutral chiral fields", len(g.fields), "| SM-neutral labels: torsion",
          [d for d in g.mod if d], "free rank", g.mod.count(0), flush=True)
    return g


if __name__ == "__main__":
    what, *arg = sys.argv[1:]
    if what == "store":
        store(arg[0])
    if what == "rules":
        rules()
    if what == "chars":
        g = labels(arg[0])
        for n in map(int, arg[1:]):
            vp.characters(g, n)
    if what == "search":
        vp.search(labels(arg[0]), arg[1], 1, float(arg[2]))
