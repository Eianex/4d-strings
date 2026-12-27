# ruff: noqa: E501
"""Self-contained certificates of the class-18 vacua of B565D9970A05, and their check equation by equation (task b565-degree9, control asked on 25 December 2026).

A certificate file (gzip JSON) holds everything needed to substitute a point without regenerating any table: the names and integer charges of the 74 even neutral fields in
the order of the table, the D-term data (Q, xi), the hidden root operators, every monomial of W up to the stated degree with its coefficient (36 digits), and the points (36 digits).
`check`   needs only json, gzip and mpmath (40 digits; works where numpy has no quadruple precision; Q, xi and the root operators are read with every digit of the file): prints |F_i|, the sum of the moduli of its terms and their ratio for every field,
          the 14 D terms, the hidden root terms and V = sum |F|^2 + sum D^2 / 2 + sum |v* E v|^2.
`store`   writes a certificate from a table of b565_walk.py + b565_top_rule_walk.py exact (the coefficients of the draw made invariant to 1e-30 with `sharp`, the points solved again in 113-bit numbers).
`compare` tells whether a table regenerated on this machine is the one of the certificate: field order, charges, D data, monomials and coefficients, with the first differences.
`rotate`  looks for a rotation of the hidden non-abelian group after which every monomial of W that is on at a point is off (least sum of |monomial|^2 over the group).
Run: python FILE check CERT.json.gz [POINT]
     PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE store TABLE.pkl OUT.json.gz SEED DEGREE HIGH(- for none) SOURCE.json(l) [TAG]
     ... python FILE compare CERT.json.gz TABLE.pkl | python FILE rotate CERT.json.gz [POINT]
"""

import gzip
import json
import sys


def load(file):
    with gzip.open(file, "rt", encoding="utf8") as h:
        return json.loads(h.read())


def check(file, point=""):
    import mpmath as mp

    mp.mp.dps = 40
    c = load(file)
    n, t = len(c["fields"]), c["table"]
    print(f"{c['model']} class {c['class']}, {n} fields, W to degree {t['degree']}: {len(c['W']['exponents'])} monomials; seed {t['seed']}, higher draw {t['high']}; table code {t['commit'][:10]}")
    coef = [mp.mpc(mp.mpf(a), mp.mpf(b)) for a, b in c["W"]["coefficients"]]
    q, xi = [[mp.mpf(z) for z in r] for r in c["Q"]], [mp.mpf(z) for z in c["xi"]]   # every digit of the file: a text with 36 digits is not cut to a double (it gave D of 1e-17 and NO on true zeros)
    worst = {}
    for name, p in c["points"].items():
        if point not in name:
            continue
        v = [mp.mpc(mp.mpf(a), mp.mpf(b)) for a, b in p["v"]]
        f, s = [mp.mpc(0)] * n, [mp.mpf(0)] * n
        for e, z in zip(c["W"]["exponents"], coef, strict=True):
            for a, (i, pw) in enumerate(e):
                x = z * pw * v[i] ** (pw - 1)
                for b, (j, pj) in enumerate(e):
                    if b != a:
                        x *= v[j] ** pj
                f[i] += x
                s[i] += abs(x)
        d = [sum(abs(v[i]) ** 2 * q[i][a] for i in range(n)) - xi[a] for a in range(len(xi))]
        ds = [sum(abs(v[i]) ** 2 * abs(q[i][a]) for i in range(n)) + abs(xi[a]) for a in range(len(xi))]
        o, osz = [], []
        for r in c["roots"]:
            o.append(sum(mp.conj(v[i]) * mp.mpf(z) * v[j] for i, j, z in r))
            osz.append(sum(abs(v[i]) * abs(mp.mpf(z)) * abs(v[j]) for i, j, z in r))
        big_v = sum(abs(x) ** 2 for x in f) + sum(x**2 for x in d) / 2 + sum(abs(x) ** 2 for x in o)
        print(f"\n{name}\n  fields on {sum(x != 0 for x in v)}, V = {mp.nstr(big_v, 3)}")
        print("  field        |v|          |F|          sum of moduli  ratio")
        rel = []
        for i, fl in enumerate(c["fields"]):
            r = abs(f[i]) / s[i] if s[i] else mp.mpf(0)
            rel.append(r)
            print(f"  {fl['name']:10s} {mp.nstr(abs(v[i]), 4):>11s}  {mp.nstr(abs(f[i]), 3):>11s}  {mp.nstr(s[i], 3):>11s}  {mp.nstr(r, 3):>11s}" + ("" if v[i] != 0 else "   (off)") + ("" if s[i] else "   no term"))
        print("  D terms (value, relative to the sum of the moduli of its terms):", [(mp.nstr(x, 3), mp.nstr(abs(x) / y, 3)) for x, y in zip(d, ds, strict=True)])
        print("  hidden roots v* E v (modulus, relative):", [(mp.nstr(abs(x), 3), mp.nstr(abs(x) / y, 3) if y else "no term") for x, y in zip(o, osz, strict=True)])
        reld = max(abs(x) / y for x, y in zip(d, ds, strict=True))
        yes = bool(big_v < mp.mpf("1e-50") and max(rel) < mp.mpf("1e-9") and reld < mp.mpf("1e-9"))     # compared in multiprecision
        worst[name] = (float(big_v), float(max(rel)), float(reld), yes)
        print(f"  largest relative F {mp.nstr(max(rel), 3)}, largest relative D {mp.nstr(reld, 3)}; a zero: V < 1e-50 and both below 1e-9 ->", "YES" if yes else "NO")
    return worst


def text(x):
    import numpy as np

    return np.format_float_scientific(x, unique=True)


def store(path, out, seed, degree, high, source, tag=""):
    import subprocess

    import b565_degree9_count as cn
    import b565_top_rule_true as tz
    import numpy as np

    k, high = int(degree), None if high == "-" else int(high)
    d, m, _ = cn.setup(path, k, int(seed), high)
    coef = tz.sharp(m)
    x = np.asarray(m.x)
    keep = x.sum(1) <= k
    commit = subprocess.run(["git", "merge-base", "HEAD", "origin/model/opus-5.5-high"], capture_output=True, text=True, check=False).stdout.strip()
    cert = {"model": d["key"], "class": d["line"], "chi": d["chi"],
            "table": {"commit": commit, "command": f"b565_walk.py table data/b565_classes.json {d['line']} T.pkl {d['kw']} {d['km']} {d['kc']} {d['kd']} {d['kn']}; b565_top_rule_walk.py exact T.pkl X.pkl", "degree": k, "seed": int(seed), "high": high,
                      "draw": "b565_degree9_count.setup(X.pkl, degree, seed, high): numpy default_rng(seed) for the terms of degree 5 to 8, default_rng(high) above 8, projected on the hidden invariants",
                      "exact": "cubic terms and 520 of 556 quartic terms from data/b565_top_rule_quartic.json, quartic ones times g_st = 1.12 over the factorials of repeated fields; everything of degree 5 or more is drawn",
                      "sharp": "coefficients made invariant under the hidden roots to 1e-30 (b565_top_rule_true.sharp); they differ from the double-precision draw by about 1e-16"},
            "fields": [{"name": str(a), "charges": np.asarray(q).astype(int).tolist()} for a, q in zip(d["keys"], d["charges"], strict=True)], "Q": np.asarray(m.Q).tolist(), "xi": np.asarray(m.xi).tolist(),
            "roots": [[[int(i), int(j), float(o[i, j])] for i, j in zip(*np.nonzero(o), strict=True)] for o in m.op],
            "W": {"exponents": [[[int(i), int(r[i])] for i in np.flatnonzero(r)] for r in x[keep]], "coefficients": [[text(z.real), text(z.imag)] for z in coef[keep]]}, "points": {}}
    raw = open(source, encoding="utf8").read()
    rows = json.loads(raw).items() if source.endswith(".json") else [(r["tag"], r) for r in map(json.loads, raw.splitlines()) if r.get("solved")]
    for name, r in rows:
        if tag not in name or (source.endswith(".json") and r["seed"] != int(seed)) or (not source.endswith(".json") and (r["degree"] != k or 1000 + r["draw"] != high)):
            continue
        v = np.array([complex(*z) for z in (r["certified"]["v"] if "certified" in r else r["v"])])
        y, big_v, _, _ = tz.fine(m, v, k, 30, 1e-15, coef)
        cert["points"][name] = {"v": [[text(z.real), text(z.imag)] for z in y], "V at storing": big_v, "source": source.split("/")[-1]}
        print(name, f"V {big_v:.1e} on {(y != 0).sum()}", flush=True)
    with gzip.GzipFile(out, "wb", mtime=0) as h:
        h.write(json.dumps(cert, separators=(",", ":")).encode())
    print("written", out, "points", len(cert["points"]), "monomials", int(keep.sum()), flush=True)


def compare(file, path):
    import b565_degree9_count as cn
    import numpy as np

    c = load(file)
    t = c["table"]
    d, m, _ = cn.setup(path, t["degree"], t["seed"], t["high"])
    names = [str(a) for a in d["keys"]]
    mine = [f["name"] for f in c["fields"]]
    print("fields here", len(names), "in the certificate", len(mine), "| same names in the same order:", names == mine, "| same set:", sorted(names) == sorted(mine))
    if names != mine:
        print("  first differences (position, here, certificate):", [(i, a, b) for i, (a, b) in enumerate(zip(names, mine, strict=False)) if a != b][:10])
        return
    q = np.array([f["charges"] for f in c["fields"]])
    print("integer charges equal:", bool((q == np.asarray(d["charges"]).astype(int)).all()))
    qa, qb = np.asarray(m.Q), np.array(c["Q"])
    print("D data: largest difference of Q", float(np.abs(qa - qb).max()), "of xi", float(np.abs(np.asarray(m.xi) - np.array(c["xi"])).max()),
          "| same D conditions up to a change of basis of the U(1):", bool(np.linalg.matrix_rank(np.c_[np.vstack([qa, m.xi]), np.vstack([qb, c["xi"]])], 1e-9) == qa.shape[1]))
    x = np.asarray(m.x)
    keep = x.sum(1) <= t["degree"]
    here = {tuple((int(i), int(r[i])) for i in np.flatnonzero(r)): z for r, z in zip(x[keep], np.asarray(m.c)[keep], strict=True)}
    there = {tuple(map(tuple, e)): complex(float(a), float(b)) for e, (a, b) in zip(c["W"]["exponents"], c["W"]["coefficients"], strict=True)}
    both = set(here) & set(there)
    print("monomials here", len(here), "in the certificate", len(there), "in both", len(both), "| largest difference of a coefficient", max((abs(here[e] - there[e]) for e in both), default=None))
    for o, r in zip(m.op, c["roots"], strict=True):
        z = np.zeros_like(np.asarray(o, float))
        for i, j, w in r:
            z[i, j] = w
        print("  hidden root operator equal:", bool(np.abs(z - o).max() < 1e-12))


def rotate(file, point="", starts=40):
    """Least of sum |monomial|^2 over the monomials of W (all degrees of the file) after a rotation exp(sum t_a E_a - conj(t_a) E_a^T) of the point."""
    import numpy as np
    from scipy.linalg import expm
    from scipy.optimize import minimize

    c = load(file)
    n = len(c["fields"])
    ops = []
    for r in c["roots"]:
        z = np.zeros((n, n))
        for i, j, w in r:
            z[i, j] = w
        ops.append(z)
    ex = np.zeros((len(c["W"]["exponents"]), n))
    for a, e in enumerate(c["W"]["exponents"]):
        for i, p in e:
            ex[a, i] = p
    lab = list(range(n))
    for o in ops:
        for a, b in zip(*np.nonzero(o), strict=True):
            la, lb = lab[a], lab[b]
            if la != lb:
                lab = [la if z == lb else z for z in lab]
    single = np.array([lab.count(z) == 1 for z in lab])
    val = lambda u: np.exp(ex @ np.log(np.where(np.abs(u) > 1e-300, u, 1e-300).astype(complex)))  # noqa: E731
    for name, p in c["points"].items():
        if point not in name:
            continue
        v = np.array([complex(float(a), float(b)) for a, b in p["v"]])
        on = v != 0
        mono = ex[:, ~on].sum(1) == 0
        alone = mono & (ex[:, ~single].sum(1) == 0)
        base = float((np.abs(val(v)) ** 2).sum())

        def cost(t, v=v, base=base):
            g = sum((t[2 * a] + 1j * t[2 * a + 1]) * o - (t[2 * a] - 1j * t[2 * a + 1]) * o.T for a, o in enumerate(ops))
            return float((np.abs(val(expm(g) @ v)) ** 2).sum()) / base

        rng, best = np.random.default_rng(1), (1.0, None)
        for _ in range(int(starts)):
            r = minimize(cost, rng.normal(size=2 * len(ops)) * rng.choice([0.1, 1, 3]), method="BFGS", options={"maxiter": 60})
            if r.fun < best[0]:
                best = (float(r.fun), r.x)
        for _ in range(3):                                               # the best one once more, to the end
            r = minimize(lambda t: np.log(cost(t) + 1e-300), best[1], method="BFGS", options={"maxiter": 300, "gtol": 1e-12})
            if cost(r.x) < best[0]:
                best = (cost(r.x), r.x)
        g = sum((best[1][2 * a] + 1j * best[1][2 * a + 1]) * o - (best[1][2 * a] - 1j * best[1][2 * a + 1]) * o.T for a, o in enumerate(ops))
        u = expm(g) @ v
        small = np.abs(u) < 1e-6 * np.abs(u).max()
        print(name, "| fields on", int(on.sum()), "| monomials on", int(mono.sum()), "| of them made only of fields that the hidden roots do not move", int(alone.sum()),
              f"| least sum |monomial|^2 after a rotation, over its value now: {best[0]:.3g}", "| fields below 1e-6 of the largest after it", int(small.sum()), "| monomials with no such field",
              int((ex[:, small].sum(1) == 0).sum()), "| largest monomial after it over the largest now", float(np.abs(val(u)).max() / np.abs(val(v)).max()), flush=True)


if __name__ == "__main__":
    {"check": check, "store": store, "compare": compare, "rotate": rotate}[sys.argv[1]](*sys.argv[2:])
