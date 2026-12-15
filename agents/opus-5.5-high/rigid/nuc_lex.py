# ruff: noqa  -- scratch (nuc-escape): lexicographic certificates from natural generators
import sys
from fractions import Fraction as Fr
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[3] / "tests"))
import test_rigid_block_rules as br
import test_rigid_non_chiral as rn
import test_rigid_vi_u1 as u

def gens(V, fc, j):
    out = {}
    for f, ch in enumerate(V["chains"]):
        n = len(ch) + 1
        if n == 2:
            out[f"T3[{f}]"] = u._y_from(V, {f: Fr(1, 2)})
            continue
        for i in range(n):
            out[f"E[{f},{i}]"] = u._y_from(V, {f: tuple(Fr(1) - Fr(1, n) if k == i else -Fr(1, n) for k in range(n))})
    n = len(V["chains"][fc]) + 1
    out["B-L"] = u._y_from(V, {fc: tuple(Fr(1, 3) if i < 3 else (Fr(-1) if i == j else Fr(0)) for i in range(n))})
    return out

def lex(V, qs, col, lr, y, fc, j):
    L = tuple(sum(q[i] for q in qs) for i in range(22))
    T3 = tuple(sum(r[i] for r in lr) for i in range(22))
    C = [q for q in qs if u._ip(q, col[0]) == 0 and u._ip(q, col[1]) == 0 and u._ip(q, T3) == 0 and u._ip(q, y) == 0]
    G = gens(V, fc, j)
    bl = G["B-L"]
    rem, steps = list(C), []
    while True:
        best = None
        for name, g in G.items():
            assert u._ip(g, L) == 0
            for s in (1, -1):
                v = [s * u._ip(g, q) for q in rem]
                if min(v) >= 0 and max(v) > 0:
                    k = sum(1 for x in v if x > 0)
                    if best is None or k > best[0]:
                        best = (k, ("+" if s > 0 else "-") + name, [q for q, x in zip(rem, v) if x > 0])
        if best is None:
            break
        steps.append((best[1], [u._ip(bl, q) for q in best[2]]))
        rem = [q for q in rem if q not in best[2]]
    left = sorted({u._ip(bl, q) for q in rem})
    return len(C), steps, left

def pos(qs, rows):
    import sympy as sp
    return tuple(sorted(qs.index(tuple(Fr(str(sp.Rational(x))) for x in r.split())) for r in rows))

def ps_like(d):
    return d[:3] == (Fr(1, 6),) * 3 and Fr(-1, 2) in d[3:]

cases = sys.argv[1:] if __name__ == "__main__" else []
for tag in cases:
    if tag == "R036":
        a = br.A_CLASS_V; qs = u._model(a)[0]; sup = pos(qs, rn._PS_VACUUM)
    elif tag in u.U1_VACUA:
        a = br.A_CLASS_VI; qs = u._model(a)[0]; sup = u.U1_VACUA[tag]
    elif tag in u.SU5_VACUA:
        a = br.A_CLASS_VI; qs = u._model(a)[0]; sup = u.SU5_VACUA[tag]
    elif tag in u.SU6SQ_VACUA:
        a = br.A_CLASS_VI; qs = u._model(a)[0]; sup = u.SU6SQ_VACUA[tag]
    else:
        a = br.A_CLASS_VI; qs = u._model(a)[0]; sup = br._VI_SUPPORTS[tag]
    V = u._vac_of(qs, sup)
    emb = u._embeddings(V)
    print(tag, [len(c) + 1 for c in V["chains"]], list(emb), flush=True)
    seen = set()
    for key, (col, lr) in emb.items():
        fc = next(i for i, c in enumerate(V["comps"]) if col[0] in c)
        for n, s, y in u._hypercharges(V, col, lr):
            d = u._diag(V, fc, y)
            if not ps_like(d):
                continue
            j = next(i for i in range(3, len(d)) if d[i] == Fr(-1, 2))
            nC, steps, left = lex(V, qs, col, lr, y, fc, j)
            sig = (key, n, tuple(st[0] for st in steps), tuple(left))
            if sig in seen:
                continue
            seen.add(sig)
            print(f"  {key} n={n} sign={s} j={j} |C|={nC} steps={steps} B-L left={left}", flush=True)
