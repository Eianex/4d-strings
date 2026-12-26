# ruff: noqa: E501
"""Vacua of the three embeddings with levels (2, 2, 10/3): extra pairs, cubic couplings of the light fields,
sparse supports, refinement (task su3-7-breaking).

Run: python FILE ends EMBEDDING_NUMBER [STARTS]     random D = F = 0 ends of one embedding, light content and couplings
     python FILE sets EMBEDDING_NUMBER              smallest sets of field blocks with vevs that leave the Standard Model group
     python FILE fine FILE.json                     refinement of the stored points in 80 digits
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import su3_7_embed as se
import su3_7_flat as sf
import su3_7_vacuum as sv

DATA = Path(__file__).parent.parent / "data"
TMP = Path("/tmp/su3-7-breaking")


def light_fields(md, sup, emb, ys, phi):
    """{(colour, weak, 6Y): orthonormal columns} of the massless chiral fields, Goldstone directions removed."""
    cnt, s, vec = sv.light(md, sup, emb, ys, phi)
    el = [md.matrix(x) for x in sf.standard(emb, ys)]
    c3, c2, c3b = sum(x @ x for x in el[:8]), sum(x @ x for x in el[8:11]), sv.cubic_casimir(el[:8])
    out = defaultdict(list)
    for k in range(vec.shape[1]):
        x = vec[:, k]
        out[sv.name(tuple(round(float(np.real(np.vdot(x, o @ x))), 4) for o in (c3, c2, c3b, el[11])))].append(x)
    return {k: np.array(v).T for k, v in out.items()}, s


def couplings(sup, li):
    """Cubic couplings of light fields: {(class, class, class): largest singular value of the pair (a, b) with c}."""
    ks = list(li)
    out = {}
    i, j, k = sup.i.T
    for a, b, c in itertools.combinations_with_replacement(range(len(ks)), 3):
        if ks[a][2] + ks[b][2] + ks[c][2] or (ks[a][1] + ks[b][1] + ks[c][1]) % 2 == 0:
            continue
        A, B, C = li[ks[a]], li[ks[b]], li[ks[c]]
        t = np.zeros((A.shape[1], B.shape[1], C.shape[1]), complex)
        for p, q, r in ((i, j, k), (i, k, j), (j, i, k), (j, k, i), (k, i, j), (k, j, i)):
            t += np.einsum("x,xa,xb,xc->abc", sup.v, A[p], B[q], C[r], optimize=True)
        m = float(np.abs(t).max())
        if m > 1e-8:
            out[" ".join(str(ks[x]).replace(" ", "") for x in (a, b, c))] = m
    return out


def pick(num):
    return sf.solutions()[num][:2]


def ends(num, starts, blocks=None, seed=5):
    md = sf.Model()
    sup = sv.Super(md)
    emb, ys = pick(num)
    pr = sv.Problem(md, sup, emb, ys)
    print("".join(emb), se.levels(emb, ys), Counter(pr.tags))
    rng = np.random.default_rng(seed)
    mask = None if blocks is None else np.array([t in blocks for t in pr.tags])
    got, t0 = {}, time.time()
    tally = Counter()
    for _ in range(starts):
        z = rng.normal(size=len(pr.tags)) + 1j * rng.normal(size=len(pr.tags))
        z, r = pr.solve(z, mask)
        if mask is not None:  # F of the switched-off neutral fields is in the residual too
            z = np.where(mask, z, 0)
        if r > 1e-9:
            tally["not a zero"] += 1
            continue
        phi = pr.basis @ z
        st = sf.structure(sf.unbroken(md, phi, 1e-3)[0])
        li, s = light_fields(md, sup, emb, ys, phi)
        m = sv.multiplets(sv.light(md, sup, emb, ys, phi)[0])
        key = (st, sv.pretty(m))
        tally[key] += 1
        if key not in got:
            got[key] = {"z": z, "r": r, "blocks": {t: round(float(np.linalg.norm(z[[x == t for x in pr.tags]])), 3) for t in dict.fromkeys(pr.tags)},
                        "lightest massive": float(s[s > 1e-6].min()), "couplings": couplings(sup, li)}
    print(f"[{time.time() - t0:.0f} s]")
    for k, n in tally.most_common():
        print(n, k)
        if k in got:
            g = got[k]
            print("    ", g["r"], g["blocks"], "lightest", round(g["lightest massive"], 6))
            print("    ", {a: round(b, 3) for a, b in g["couplings"].items() if "(1,1,0)" not in a})
    return pr, got, tally


def sets(num):
    """Minimal block supports: D-flat with the Standard Model group; then with F = 0 (cubic)."""
    md = sf.Model()
    sup = sv.Super(md)
    emb, ys = pick(num)
    pr = sv.Problem(md, sup, emb, ys)
    names = list(dict.fromkeys(pr.tags))
    # B1, B2 play the same role: keep B2 only with B1
    rng = np.random.default_rng(3)
    gen = md.gen.reshape(-1, md.dim, md.dim)
    good, rows, t0 = [], [], time.time()
    for size in range(1, len(names) + 1):
        for c in itertools.combinations(names, size):
            if any(set(g) <= set(c) for g in good) or ("B2" in c and "B1" not in c):
                continue
            mask = np.array([t in c for t in pr.tags])
            best = None
            for _ in range(2):
                z = np.where(mask, rng.normal(size=len(mask)) + 1j * rng.normal(size=len(mask)), 0)
                z, _ = pr.flow(z, 300)
                if z is None or np.linalg.norm(pr.moment(z)) > 1e-9:
                    continue
                phi = pr.basis @ z
                tp = gen @ phi
                s = np.linalg.svd(np.hstack([tp.real, tp.imag]), compute_uv=False)
                d = int((s < 1e-3).sum())
                best = d if best is None else min(best, d)
            if best != 12:
                continue
            good.append(c)
            # F: solve inside the support, all neutral F-terms counted
            res = Counter()
            for _ in range(6):
                z = np.where(mask, rng.normal(size=len(mask)) + 1j * rng.normal(size=len(mask)), 0)
                z, r = pr.solve(z, mask)
                if r > 1e-9:
                    res["no zero"] += 1
                    continue
                phi = pr.basis @ z
                st = sf.structure(sf.unbroken(md, phi, 1e-3)[0])
                res[st, sv.pretty(sv.multiplets(sv.light(md, sup, emb, ys, phi)[0])) if st == (12, 1) else ""] += 1
            rows.append([c, {str(k): v for k, v in res.items()}])
            print(c, dict(res), f"[{time.time() - t0:.0f} s]", flush=True)
    (DATA / f"su3_7_sets_{num}.json").write_text(json.dumps({"embedding": "".join(emb), "Y": [[str(v) for v in y] for y in ys], "minimal D-flat supports (B2 only together with B1) and F = 0 ends": rows}, indent=0))


if __name__ == "__main__":
    if sys.argv[1] == "ends":
        ends(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 20, sys.argv[4].split(",") if len(sys.argv) > 4 else None)
    elif sys.argv[1] == "sets":
        sets(int(sys.argv[2]))
