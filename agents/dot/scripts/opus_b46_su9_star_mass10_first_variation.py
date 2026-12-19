"""First variation of W7 C4F3 charged mass under arbitrary Cs map.

At the leading parallel star the flavor tensor is symmetric. Allow
independent variations of hidden, visible-10 and anti10 components;
this bounds every linear heavy-compensator map preserving SM.
"""

from itertools import combinations, permutations, product

from opus_b46_su9_star_w7_flat import orders
from opus_b46_su9_star_w9 import forms
from opus_b46_su9_w7_invariants import invariant

E, bg, ff = forms()
# First variation of all Cs slots, at fixed F with the fully
# symmetric leading sum over class-ordered TRI. Allow arbitrary
# SM-invariant linear map on the C hidden, plus10 and minus10 blocks.
total = 0
for vv in ((0, 1), (0, 3), (3, 4)):
    plus = {tuple(i for i in range(5) if i not in vv): 1}
    for k in range(5, 9):
        minus = {vv + (k,): 1}
        # Independent first variations of C_s evaluated on background,
        # plus10, minus10. These are enough for every linear map Cs(Ct).
        for mode, delta in (
            [("bg", {t: 1}) for t in combinations(range(5, 9), 3)]
            + [("plus", plus)]
            + [("minus", {vv + (j,): 1}) for j in range(5, 9)]
        ):
            for species in (("s", "t", "t", "t"), ("s", "s", "s", "t")):
                for ass in product(range(4), repeat=3):
                    val = 0
                    for tri in orders():
                        vs = ff(tri)
                        for i, j in permutations(range(4), 2):
                            fs = [bg] * 4
                            fs[i] = plus
                            fs[j] = minus
                            for slot in range(4):
                                if species[slot] != "s":
                                    continue
                                tag = "plus" if slot == i else "minus" if slot == j else "bg"
                                if tag != mode:
                                    continue
                                f = fs.copy()
                                f[slot] = delta
                                val += invariant(f, vs, ass)
                    assert not val, (vv, k, mode, delta, species, ass, val)
                    total += 1
assert total == 3 * 4 * 9 * 2 * 64
print("all first variations zero", total, flush=True)
