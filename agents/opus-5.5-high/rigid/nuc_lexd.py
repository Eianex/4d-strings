# ruff: noqa  -- scratch (nuc-escape): direct Pati-Salam Y for R036 and "60", then nuc_lex
import itertools
import sys
from fractions import Fraction as Fr
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[3] / "tests"))
sys.path.insert(0, sys.argv[0].rsplit("/", 1)[0])
import test_rigid_block_rules as br
import test_rigid_non_chiral as rn
import test_rigid_vi_u1 as u
from nuc_lex import lex, pos

H = Fr(1, 2)
for tag in sys.argv[1:]:
    if tag == "R036":
        a = br.A_CLASS_V; qs = u._model(a)[0]; sup = pos(qs, rn._PS_VACUUM)
    else:
        a = br.A_CLASS_VI; qs = u._model(a)[0]; sup = br._VI_SUPPORTS[tag]
    V = u._vac_of(qs, sup)
    emb = u._embeddings(V)
    su2 = [f for f, ch in enumerate(V["chains"]) if len(ch) == 1]
    print(tag, [len(c) + 1 for c in V["chains"]], list(emb), flush=True)
    seen = set()
    for key, (col, lr) in emb.items():
        fc = next(i for i, c in enumerate(V["comps"]) if col[0] in c)
        n6 = len(V["chains"][fc]) + 1
        lf = next(i for i, c in enumerate(V["comps"]) if lr[0] in c)
        js = [5] if lf == fc else [j for j in range(3, n6)]
        for j in js:
          for sg in (1, -1):
            base = tuple(sg * (Fr(1, 6) if i < 3 else (-H if i == j else Fr(0))) for i in range(n6))
            for cs in itertools.product((-1, 0, 1), repeat=len(su2)):
                spec = {fc: base}
                for g, c in zip(su2, cs):
                    if g != lf:
                        spec[g] = c
                if lf in spec and lf != fc:
                    continue
                y = u._y_from(V, spec)
                cont = u._sm_content(V, col, lr, y)
                ok = [n for n in (1, 2, 3) for t in u._targets(1) if cont == {k: n * m for k, m in t.items()}]
                if not ok:
                    continue
                nC, steps, left = lex(V, qs, col, lr, y, fc, j)
                print('   Y', [str(x) for x in y])
                sig = (key, j, tuple(s[0] for s in steps))
                if sig in seen:
                    continue
                seen.add(sig)
                print(f"  {key} n={ok} j={j} T3s={[str(c) for c in cs]} |C|={nC} steps={steps} left={left}", flush=True)
