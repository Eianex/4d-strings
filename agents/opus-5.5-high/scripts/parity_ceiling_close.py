# ruff: noqa: E501
"""What an exact matter parity allows at most, with no value of any coefficient (parity-ceiling, second part). Uses the programs of lean-fine on other contents.

defs     DEFS_OUT KEY           one content alone in the format of a2cubed_check_models.load (KEY of a2cubed_wide.json, or `content66` for a row of the 78)
vectors  DEFS OUT               every matter parity: Cartan D = 0, U(1) broken, ranks of X v and X^+ v on the broken vectors with hypercharge (lean_m11.Hidden)
classes  DEFS OUT               one parity of each class under the hidden Weyl group whose vectors can all be massive with D = 0, and its cubic tops
orders   DEFS OUT K DEG [LIST]  pairs, Yukawa ranks, mu, seesaw with everything on, and the rational weight of W (lean_m11_parity.orders)
stable   DEFS OUT               decides D = 0 with every hidden generator for a general vev on the even fields (Kempf-Ness: descent along the complexified group orbit)
scan     TMP OUT.jsonl KEY      one content through all the tests of a parity: Cartan D = 0, U(1), vectors, D = 0 with every generator, cubic top (one line per content)
keys                            the 169 contents
points   DEFS OUT               one point with D = 0 for every hidden generator in each class: what stays unbroken
Run: python FILE WHAT ...
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import a2cubed_check_models as cm
import lean_m11 as lm
import lean_m11_parity as lp
import numpy as np
import parity_ceiling_symmetry as sy
import wide_proton_scan as ws
from scipy.linalg import expm
from scipy.optimize import linprog

DATA = Path(__file__).resolve().parents[1] / "data"
lp.guard = lm.guard = lambda _: ws  # the limit of the other machine; here `ulimit -v`


def defs(out, key):
    if key.startswith("content"):
        sy.old(DATA / "a2cubed_definitions.json", DATA / "a2cubed_check.jsonl", key[7:], out)
        d = json.loads(Path(out).read_text(encoding="utf8"))
    else:
        d = json.loads((DATA / "a2cubed_wide.json").read_text(encoding="utf8"))
        d = {"cases": {k: v | {"432 chi": [0] * 22} for k, v in d["cases"].items()}, "models": d["models"]}
    d["models"] = [m for m in d["models"] if m["key"] == key]
    assert len(d["models"]) == 1
    d["models"] += [d["models"][0] | {"key": f"pad{k}"} for k in range(25)]  # the loader looks for a list of more than 20
    Path(out).write_text(json.dumps(d), encoding="utf8")


def vectors(path, out):
    key, g, _ = lp.start(path)
    h, rng, got = lm.Hidden(g.f, g), np.random.default_rng(7866), Counter()
    chis = [c for c, _ in sy.parities(g)]
    number, _ = sy.classes(g, chis)
    for chi, k in zip(chis, number, strict=True):
        on = [i for i, j in enumerate(g.s) if int(np.dot(g.co[j], np.array(chi, object))) % 2 == 0]
        r = h.ranks(chi, 2, rng)
        full = int(np.linalg.matrix_rank(g.A[:, on], tol=1e-7)) == g.r
        got[k, len(on), g.flat(on) is not None, full, r["vectors"], r["plus"], r["minus"], r["either"]] += 1
    names = ("class under the hidden Weyl group", "even neutral fields", "Cartan D = 0", "every U(1) broken", "vectors with 6Y > 0", "rank X v", "rank X^+ v", "rank of both together")
    res = {"key": key, "parities": len(chis), "classes": [dict(zip(names, k, strict=True)) | {"characters": v} for k, v in sorted(got.items())]}
    Path(out).write_text(json.dumps(res) + "\n", encoding="utf8")
    for c in res["classes"]:
        print(list(c.values()))
    print(key, "parities", len(chis), "all vectors massive with D = 0 not excluded", sum(v for k, v in got.items() if k[2] and k[3] and min(k[5:7]) == k[4]), round(cm.memory()), "MB", flush=True)


def classes(path, out):
    key, g, m = lp.start(path)
    h, rng, cub = lm.Hidden(g.f, g), np.random.default_rng(7866), m.cubic_up()
    chis = [c for c, _ in sy.parities(g)]
    number, _ = sy.classes(g, chis)
    res = {"key": key, "classes": []}
    for k in sorted(set(number)):
        every = [c for c, n in zip(chis, number, strict=True) if n == k]
        chi = every[0]
        r = h.ranks(chi, 2, rng)
        m.symmetry([(np.array(chi, dtype=object), 2)])
        if min(r["plus"], r["minus"]) < r["vectors"] or g.flat([i for i, j in enumerate(g.s) if m.ph[j] == (0,)]) is None:
            continue
        tops = [[m.name(i) for i in x] for x in cub if [lp.parity(m, i) for i in x] == [1, 1, 0]]
        res["classes"].append({"class": k, "invariant charged": len(m.vev), "Cartan D = 0": True, "characters": len(every), "chi": chi, "all": every, "cubic tops kept": tops})
        print(len(res["classes"]) - 1, "class", k, "even fields", len(m.vev), "characters", len(every), "tops", tops, flush=True)
    Path(out).write_text(json.dumps(res) + "\n", encoding="utf8")


def generators(g, h):
    """Hermitian generators on the neutral components: Cartan charges with their Fayet-Iliopoulos values, and the two real parts of every root without hypercharge."""
    idx, a = g.s, g.A
    t = [np.diag(q).astype(complex) for q in a]
    b = [*(g.b / np.abs(g.b).max())]
    for _, y, x in h.ops:
        x = x[np.ix_(idx, idx)]
        if not y and np.abs(x).max() > 1e-9:
            t += [(x + x.T) / 2, (x - x.T) / 2j]
            b += [0, 0]
    return np.array(t), np.array(b, float)


def descend(t, b, v, steps=4000):
    """Newton descent of |g v|^2 / 2 - b.log g on the orbit of v: it ends at D = 0 if v is stable, at the least |D| of the orbit otherwise. Returns (v, |D|)."""
    f = lambda v: np.einsum("i,kij,j->k", v.conj(), t, v).real - b  # noqa: E731
    d, mu = f(v), 1e-2
    for _ in range(steps):
        tv = t @ v
        hess = 2 * (tv.conj() @ tv.T).real
        x = np.linalg.solve(hess + mu * np.eye(len(b)), d)
        x *= min(1, 1 / np.abs(x).max())
        w = expm(-np.einsum("k,kij->ij", x, t)) @ v
        e = f(w)
        if np.linalg.norm(e) < np.linalg.norm(d):
            done = np.linalg.norm(d) - np.linalg.norm(e) < 1e-13
            v, d, mu = w, e, max(mu / 4, 1e-13)
            if np.linalg.norm(d) < 1e-13 or done:
                break
        elif mu > 1e6:
            break
        else:
            mu *= 8
    return v, float(np.linalg.norm(d))


def turned(t, b, h, g, v, on):
    """v turned by the hidden group until its D is in the Cartan part (Jacobi), then the smallest covector y with y.q >= 0 on the fields that stay on and y.b < 0."""
    idx = g.s
    ops = [x[np.ix_(idx, idx)] for _, y, x in h.ops if not y]
    ops = [x for x in ops if np.abs((x @ np.diag(on)) * on[:, None]).max() > 1e-9]
    for _ in range(300):
        off = [v.conj() @ x @ v for x in ops]
        k = int(np.argmax(np.abs(off)))
        if abs(off[k]) < 1e-12:
            break
        x = ops[k]
        dz = (v.conj() @ (x @ x.T - x.T @ x) @ v).real  # D along the coroot
        th, ph = 0.5 * np.arctan2(2 * abs(off[k]), dz), np.angle(off[k])
        best = min((expm(s * th * (np.exp(1j * f) * x - np.exp(-1j * f) * x.T)) @ v for s in (1, -1) for f in (ph, -ph)), key=lambda w: abs(w.conj() @ x @ w))
        v = best
    size = np.abs(v)
    for cut in np.sort(size)[::-1]:
        s = np.flatnonzero(size >= max(cut, 1e-12))
        # largest set of the biggest fields that one covector still allows
        z = linprog(g.b / np.abs(g.b).max(), A_ub=-g.A[:, s].T, b_ub=np.zeros(len(s)), bounds=(-1, 1), method="highs")
        if z.fun > -1e-7:
            break
        good = z.x
    w = g.A.T @ good
    return v, good, w


def covers(ops, on, w, rng):
    """Is every even vev on the orbit of one with y.q >= 0? Rank of (those directions) + (even roots acting on one of them) against the number of even fields.
    The map from (compact flag variety) x (that subspace) is closed, so full rank at one point means: every even vev."""
    keep = on & (w > -1e-7)
    v = (rng.normal(size=len(w)) + 1j * rng.normal(size=len(w))) * keep
    rows = [np.eye(len(w))[i] for i in np.flatnonzero(keep)] + [z for x in ops for z in (x @ v, x.T @ v) if np.abs(z[~on]).max() < 1e-12]
    return int(keep.sum()), int(np.linalg.matrix_rank(np.array(rows)[:, on], tol=1e-8)), int(on.sum())


def decide(g, h, t, b, on, steps=200):
    """D = 0 with every generator for a general vev on the even fields `on`: least |D| on its orbit and, if it is not zero, the certificate that no even vev has D = 0."""
    ops, out = [x[np.ix_(g.s, g.s)] for _, y, x in h.ops if not y], []
    for seed in range(2):
        rng = np.random.default_rng(seed)
        z = rng.normal(size=(2, len(g.s)))
        v, d = descend(t, b, (z[0] + 1j * z[1]) * on / 8, steps)
        o = {"least |D|": d}
        if d > 1e-9:
            _, y, w = turned(t, b, h, g, v, on)
            k = covers(ops, on, w, rng)
            o |= {"covector: y.FI": float(y @ g.b / np.abs(g.b).max()), "fields with y.q >= 0, rank with the roots, even fields": k, "D = 0 impossible": k[1] == k[2], "charges y.q": np.round(w / np.abs(w).max(), 6).tolist()}
        out.append(o)
    return out


def stable(path, out, steps="400"):
    _, g, m = lp.start(path)
    h = lm.Hidden(g.f, g)
    t, b = generators(g, h)
    p = Path(out)
    res = json.loads(p.read_text(encoding="utf8"))
    for c in res["classes"]:
        m.symmetry([(np.array(c["chi"], dtype=object), 2)])
        r = c["D = 0 for a general even vev"] = decide(g, h, t, b, np.array([m.ph[j] == (0,) for j in g.s]), int(steps))
        print("class", c["class"], [{k: v for k, v in o.items() if k != "charges y.q"} for o in r], flush=True)
    p.write_text(json.dumps(res) + "\n", encoding="utf8")


def keys():
    d = json.loads((DATA / "a2cubed_wide.json").read_text(encoding="utf8"))
    return [f"content{k}" for k in range(len(json.loads((DATA / "a2cubed_definitions.json").read_text(encoding="utf8"))["models"]))] + [m["key"] for m in d["models"] if all(m["passes [P<=18, F3, F4, F5]"])]


def scan(tmp, out, key):
    defs(tmp, key)
    _, g, m = lp.start(tmp)
    h, rng, cub, t0 = lm.Hidden(g.f, g), np.random.default_rng(7866), m.cubic_up(), time.time()
    (t, b), chis, rows = generators(g, h), [c for c, _ in sy.parities(g)], []
    number = sy.classes(g, chis)[0] if chis else []
    for k in sorted(set(number)):
        every = [c for c, n in zip(chis, number, strict=True) if n == k]
        chi = every[0]
        m.symmetry([(np.array(chi, dtype=object), 2)])
        on = np.array([m.ph[j] == (0,) for j in g.s])
        c = {"class": k, "characters": len(every), "chi": chi, "even fields": int(on.sum()), "Cartan": g.flat(np.flatnonzero(on).tolist()) is not None}
        rows.append(c)
        if c["Cartan"]:
            r = h.ranks(chi, 2, rng)
            c["vectors"] = [r["vectors"], r["plus"], r["minus"]]
            c["D"] = [{k: v for k, v in o.items() if k != "charges y.q"} for o in decide(g, h, t, b, on)]
            c["cubic tops"] = [[m.name(i) for i in x] for x in cub if [lp.parity(m, i) for i in x] == [1, 1, 0]]
            c["verdict"] = "D = 0" if all(o["least |D|"] < 1e-9 for o in c["D"]) else "impossible" if all(o.get("D = 0 impossible") for o in c["D"]) else "open"
    with open(out, "a", encoding="utf8") as fo:
        fo.write(json.dumps({"key": key, "parities": len(chis), "classes": rows}) + "\n")
    n = Counter(c.get("verdict", "no Cartan solution") for c in rows)
    print(key, "parities", len(chis), "classes", len(rows), dict(n), "of D = 0: with top", sum(c.get("verdict") == "D = 0" and bool(c["cubic tops"]) for c in rows), "vectors missing", sum(c.get("verdict") == "D = 0" and min(c["vectors"][1:]) < c["vectors"][0] for c in rows), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)


def points(path, out):
    _, g, _ = lp.start(path)
    h, p = lm.Hidden(g.f, g), Path(out)
    res = json.loads(p.read_text(encoding="utf8"))
    for c in res["classes"]:
        if c["Cartan D = 0"]:
            c["point with D = 0"] = h.point(c["chi"], 2)
            print(c["invariant charged"], json.dumps(c["point with D = 0"]), flush=True)
    p.write_text(json.dumps(res) + "\n", encoding="utf8")


if __name__ == "__main__":
    {"defs": defs, "vectors": vectors, "classes": classes, "orders": lp.orders, "points": points, "stable": stable, "scan": scan, "keys": lambda: print(*keys())}[sys.argv[1]](*sys.argv[2:])
