# ruff: noqa  -- scratch (nuc-escape): B - L / Y / T3 tables quoted in notes/rigid-nuc-escape.md
import sys
from collections import Counter
from fractions import Fraction as Fr
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[3] / "tests"))
import test_rigid_nuc_escape as t
import test_rigid_block_rules as br
import test_rigid_vi_u1 as u
qs, L, V, col, lr, fc = t._setup(br.A_CLASS_VI, u.U1_VACUA["u1a"], "c1-L1w")
y = t._Y_U1A
bl, s = t._b_minus_l(V, fc, y)
T3 = tuple(sum(r[i] for r in lr) for i in range(22))
sing = [q for q in qs if u._ip(q, col[0]) == 0 and u._ip(q, col[1]) == 0 and u._ip(q, T3) == 0]
print("u1a s", s, "B-L values on SM singlets with Y:", Counter((u._ip(bl, q), u._ip(y, q)) for q in sing if u._ip(bl, q)))
print("u1a |SM singlets|", len(sing), "|C|", len(t._candidates(qs, col, lr, y)))
qs, L, V, col, lr, fc = t._setup(br.A_CLASS_VI, u.SU5_VACUA["s5a"], "c1-L2")
y = t._Y_S5A
bl, s = t._b_minus_l(V, fc, y)
sing = [q for q in qs if u._ip(q, col[0]) == 0 and u._ip(q, col[1]) == 0 and u._ip(q, lr[0]) == 0]
print("s5a s", s, Counter((u._ip(bl, q), u._ip(y, q)) for q in sing if u._ip(bl, q)))
C = t._candidates(qs, col, lr, y)
info = u._model(br.A_CLASS_VI)[1]
for q in C:
    if u._ip(bl, q):
        print("  cand B-L", u._ip(bl, q), "twist", info[q][0], "T3'", u._ip(q, V["chains"][0][0]) / 2,
              "SU6 diag", [str(x) for x in u._diag(V, 2, q)] if False else "", "vev?", q in V["vev"])
print("s5a y.T3' coefficient", u._ip(y, V["chains"][0][0]))
import itertools
import test_rigid_non_chiral as rn
qs, L = t._spectrum(br.A_CLASS_V)
sup = t._pos(qs, rn._PS_VACUUM)
qs, L, V, col, lr, fc = t._setup(br.A_CLASS_V, sup, "c3-L3w")
su2 = [f for f, ch in enumerate(V["chains"]) if len(ch) == 1]
T3 = tuple(sum(r[i] for r in lr) for i in range(22))
sing = [q for q in qs if u._ip(q, col[0]) == 0 and u._ip(q, col[1]) == 0 and u._ip(q, T3) == 0]
for sg, fr, c in itertools.product((1, -1), su2, (1, -1)):
    base = tuple(sg * (Fr(1, 6) if i < 3 else (-t.H if i == 5 else Fr(0))) for i in range(6))
    y = u._y_from(V, {fc: base, fr: c})
    if t._families(V, col, lr, y) != [2]:
        continue
    bl, s = t._b_minus_l(V, fc, y)
    print("R036", sg, fr, c, Counter((u._ip(bl, q), u._ip(y, q), u._ip(q, V["chains"][fr][0]) / 2) for q in sing if u._ip(bl, q)))
