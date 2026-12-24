"""Hidden non-abelian factors of the N = 1 models, complete, with their exact matter.

dot   golay (2,1), 1010 (1,2), 0110 (1,1) of local-dot-bridge. The gauge bosons E_a + E_-a of the
      left roots with theta a = -a are neutral under the rank-14 Cartan: an A2 of such roots gives
      SU(2) at level 4 (SO(3) inside SU(3)_1), an A1 gives one more U(1). `check` = the Weyl count
      of the exact engine (e6_dot_three_check.txt) minus everything listed: must be zero.
      Spins under SU(2)_4: 1 for the momenta of theta^0, theta^2 with a weight of norm 2/3 on it
      (theta pairs 3 with 3bar), 1/2 for every state of theta and theta^3 (twist fields, h = 1/8).
For each factor: level, sum of T(R) (1/2 for a fundamental), b = 3 C2 - sum T (minus sign: not
asymptotically free) with all the matter, with the part that is chiral under SM x that factor, and
without matter; whether hypercharge lies partly inside; anomaly sum T(R) q = k Tr q / 24.
Best case: m_3/2 = N x 2.5 x M^3 exp(-8 pi^2 k ReS / N) e^(K/2) all flavours at the string scale.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;<scripts of the branches
     local-dot-bridge and local-dot-three-vacua> python FILE [--save]
"""

import contextlib
import io
import json
import math
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
ENGINE = {"golay 21 susy": 346, "1010 12 susy": 354, "0110 11 susy": 342}
KY = {"golay 21 susy": "2,1,13/3", "1010 12 susy": "1,2,14/3", "0110 11 susy": "1,1,17/3"}


def index(lab, dim, sim):
    """T(R) (1/2 for the fundamental) from the highest weight and the dimension; sim: coroots."""
    n = len(lab)
    inv, lab = np.linalg.inv(2 * sim @ sim.T / (sim[0] @ sim[0])), np.array(lab, float)
    return Fr(dim * (lab @ inv @ lab + 2 * lab @ inv @ np.ones(n)) / (2 * n * (n + 2))
              ).limit_denominator(1000)


def scale(k, n, inv):
    """m_3/2 (GeV) of W = N Lambda^3 for 4 pi Re S = inv, no matter below the string scale."""
    s = inv / 4 / math.pi
    return n * 2.5 * .216**3 * 2**1.5 * math.exp(-8 * math.pi**2 * k * s / n) / math.sqrt(
        2 * s) * 2.435e18


def row(name, level, lab_t, lab_net, n, extra):
    c2 = Fr(n)
    return {"factor": name, "level": level, "sum T": str(lab_t), "b all": str(3 * c2 - lab_t),
            "b chiral": str(3 * c2 - lab_net), "b pure": str(3 * c2), **extra}


def dot(name):
    import e6_dot_golay_flavour as gf
    import e6_dot_lattices as dl
    import e6_dot_n1_spectrum as spec
    import e6_dot_three as t3

    r = json.loads((dl.DATA.parent / "e6_dot_three_models.json").read_text())[name]
    x = t3.lattice(r["lattice"])
    t3.shift(x, r)
    with contextlib.redirect_stdout(io.StringIO()):
        reps, cut, sim, y, _, u, (q, num, sec, v) = gf.load(name)
        roots = spec.factors(v, spec.load(name)[1])
    # reversed roots
    rev = x.roots[np.abs(x.roots @ x.ch).max(1) < 1e-6]
    ip = np.round(rev @ x.g @ rev.T).astype(int)
    left, comps = set(range(len(rev))), []
    while left:
        c = {left.pop()}
        while new := {j for j in left if any(ip[i, j] for i in c)}:
            c |= new
            left -= new
        comps.append(rev[sorted(c)])
    size = Counter(len(c) for c in comps)
    assert set(size) <= {2, 6} and size[6] == 1
    a2 = next(c for c in comps if len(c) == 6)
    extra_vectors = 3 * size[6] + size[2]
    check = ENGINE[name] - int(num.sum()) - len(v) - 14 - extra_vectors
    trq = (num[:, None] * q).sum(0)                       # gauginos and Cartan add nothing

    out = []
    for i in range(1, len(sim)):
        s, lv = sim[i], round(2 / (roots[i]**2).sum(1).max())
        rank, tot, mult = len(s), Fr(0), Counter()
        anom = np.zeros(14)
        for lab, p, _, k, dim in reps:
            fl = tuple(int(t) for t in lab[cut[i]:cut[i + 1]])
            d = dimension(fl, s)
            t = index(fl, d, s)
            tot += t * k * dim / d
            # abelian part of the charge
            ab = p - np.linalg.lstsq(np.vstack(sim).T, p, rcond=None)[0] @ np.vstack(sim)
            anom += float(t * k * dim / d) * ab
            if t:
                mult["".join(map(str, fl))] += k * dim // d
        # content under SM x factor: weights of colour, weak, Y and highest weights of the factor
        net = defaultdict(int)
        for w, n in weights(q, num, sim, y, i):
            net[w] += n
        chi, left_over = Fr(0), {}
        for (sm, fl), n in net.items():
            m = net.get((tuple(-z for z in sm), conjugate(fl, s)), 0)
            if n > m:
                chi += index(fl, dimension(fl, s), s) * (n - m)
                if min(sm[:3]) >= 0:
                    left_over[str((sm, "".join(map(str, fl))))] = n - m
        yin = float(np.linalg.norm(np.linalg.lstsq(s.T, y, rcond=None)[0] @ s)**2 / (y @ y))
        want = lv * trq / 24
        out.append(row(f"SU({rank + 1})", lv, tot, chi, rank + 1, {
            "role": "weak" if i == 1 else "contains part of Y" if yin > 1e-6 else "hidden",
            "matter": dict(mult), "chiral under SM (l1, l2, lw, 6Y) x factor": left_over,
            "part of Y^2": round(yin, 3),
            "anomaly sum T q - k Tr q/24": float(np.abs(anom - want).max())}))
    # the SU(2) of level 4
    n3 = defaultdict(int)
    pr = np.linalg.pinv(a2 @ x.g @ a2.T) @ a2 @ x.g
    for a, pts in ((0, x.roots[~x.fix]), (2, x.sector2(np.array(r["h3"]) @ x.b / 3)[0])):
        c = np.einsum("ni,ij,nj->n", pts, x.g, pts @ pr.T @ a2)
        for p, z in zip(pts @ x.ch, c, strict=True):
            if abs(z - 2 / 3) < 1e-5 and np.abs(p).max() > 1e-6:
                n3[a, tuple(np.round(p, 5) + 0.)] += 1
            else:
                assert abs(z) < 1e-5 or np.abs(p).max() < 1e-6 or a == 0, z
    total, anom, chir = Fr(0), np.zeros(14), defaultdict(Fr)
    sm = np.vstack([sim[0], sim[1], 6 * y])

    def add(p, spin2, k):
        nonlocal total, anom
        t = {1: Fr(1, 2), 2: Fr(2)}[spin2]
        total += t * k
        anom += float(t * k) * p
        chir[tuple(np.round(sm @ p).astype(int).tolist()), spin2] += t * k
    trip = Counter()
    for (a, p), n in n3.items():
        # momenta p, theta p: 3 + 3bar -> one spin 1 for the right-movers of each theta eigenvalue
        assert n % 6 == 0, (a, n)
        if a == 2:
            for hel in x.right["susy"][2]:
                add(np.array(p) * (1 if hel[0] < 0 else -1), 2, n // 6)
                trip["triplets theta^2"] += n // 6
        else:
            trip["theta^0 momenta"] += n
    for p, k, s in zip(q, num, sec, strict=True):
        if s in (1, 3):
            assert k % 2 == 0
            add(p, 1, k // 2)
            trip[f"doublets theta^{s}"] += int(k) // 2
    net4 = sum((max(t - chir.get((tuple(-z for z in w), j), 0), 0) for (w, j), t in chir.items()),
               Fr(0))
    out.append(row("SU(2)", 4, total, net4, 2, {
        "role": "hidden, neutral under the rank-14 Cartan", "matter": {str(k): v for k, v in
                                                                       trip.items()},
        "chiral under SM (l1, l2, lw, 6Y), 2j: sum T": {str(z): str(t - chir.get(
            (tuple(-i for i in z[0]), z[1]), 0)) for z, t in chir.items() if min(z[0][:3]) >= 0
            and t > chir.get((tuple(-i for i in z[0]), z[1]), 0)},
        "part of Y^2": 0., "anomaly sum T q - k Tr q/24": float(np.abs(anom - trq / 6).max())}))
    return {"levels": KY[name], "Weyl of the engine minus listed": check,
            "vectors": 14 + len(v) + extra_vectors, "extra U(1) from reversed A1": size[2],
            "|Tr q|": float(np.linalg.norm(trq)), "factors": out}


def weights(q, num, sim, y, i):
    """[((SM weight), highest weight of the factor i)], number] of the charged states."""
    lab = np.round(q @ np.vstack([sim[0], sim[1], 6 * y]).T).astype(int)
    f = np.round(q @ sim[i].T).astype(int)
    acc = defaultdict(int)
    for a, b, n in zip(lab, f, num, strict=True):
        acc[tuple(a.tolist()), tuple(b.tolist())] += int(n)
    return list(highest(acc, sim[i]).items())


def lowest(lab, sim):
    """Lowest weight of the representation: reflect while a label is positive."""
    a, w = np.round(2 * sim @ sim.T / (sim[0] @ sim[0])).astype(int), np.array(lab)
    while (w > 0).any():
        k = int(np.argmax(w))
        w = w - w[k] * a[k]
    return tuple(int(t) for t in w)


def conjugate(lab, sim):
    return tuple(-t for t in lowest(lab, sim))


def dimension(lab, sim):
    """Weyl formula for A_n in any order of the simple roots."""
    a, n = np.round(2 * sim @ sim.T / (sim[0] @ sim[0])).astype(int), len(lab)
    end = next(i for i in range(n) if (a[i] == -1).sum() < 2)
    chain = [end]
    while len(chain) < n:
        chain.append(next(j for j in range(n) if a[chain[-1], j] == -1 and j not in chain))
    x, d = [lab[i] for i in chain], 1.
    for i in range(n):
        for j in range(i, n):
            d *= (sum(x[i:j + 1]) + j - i + 1) / (j - i + 1)
    return round(d)


def highest(acc, sim):
    """Weyl-character inversion in the factor: {(sm, highest weight): multiplicity}."""
    rank, a = len(sim), np.round(2 * sim @ sim.T / (sim[0] @ sim[0])).astype(int)
    rho, orb = (1,) * rank, {}
    todo = [(rho, 1)]
    while todo:
        w, e = todo.pop()
        if w in orb:
            continue
        orb[w] = e
        for k in range(rank):
            todo.append((tuple(int(t) for t in np.array(w) - w[k] * a[k]), -e))
    out = {}
    for sm, w in {(s, w) for s, w in acc}:
        if min(w) >= 0:
            m = sum(e * acc.get((sm, tuple(p + 1 - t for p, t in zip(w, o, strict=True))), 0)
                    for o, e in orb.items())
            if m and any(w):
                out[sm, w] = m
    return out


def main(save):
    out = {}
    for name in ENGINE:
        out[name] = r = dot(name)
        print("==", name, {k: v for k, v in r.items() if k != "factors"})
        for f in r["factors"]:
            print("  ", f)
    best = out["best case m_3/2 (GeV) at 4 pi Re S = 7, 10, 12.5, 14, 20, 25"] = {
        f"SU({n}) level {k}": [float(f"{scale(k, n, x):.2g}") for x in (7, 10, 12.5, 14, 20, 25)]
        for n, k in ((3, 1), (2, 1), (4, 2), (3, 2), (2, 2), (2, 4))}
    for k, v in best.items():
        print("  ", k, v)
    if save:
        (DATA / "e6_dilaton_hidden.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main("--save" in sys.argv)
