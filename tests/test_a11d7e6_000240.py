"""R113. Continues astra's #130 while astra is offline (owner, 2026-12-15).

The A11D7E6 completions of R094 (order-3 and order-2 left twists, F = A2(2) in D7) with the
visible shift 000240 (visible SU(3)^3) instead of 000123. Both are anomaly free up to the
universal Green-Schwarz form with *no* anomalous U(1). Visible chiral content under SU(3)^3:
the order-3 completion is vector-like; the order-2 one has one (3b,3b,3), one (3b,3,3) and six
(3,1,3b) (left-handed, R088 sign), with no complete trinification family
(3,3b,1) + (1,3,3b) + (3b,1,3). About 70 s (order 3) and 115 s (order 2, under
STRINGS4D_SLOW=1) on 2 shared CPUs.
"""

import os
from collections import Counter

import pytest

from test_a11d7e6_completion import build, spectrum
from test_other_completions import ORDER_THREE
from test_power_completions import anomaly

POS = [tuple(r if i // 2 == k else 0 for i, r in enumerate(pair * 3))
       for k in range(3) for pair in ((2, -1), (-1, 2), (1, 1))]
NAME = {(0, 0): "1", (1, 0): "3", (0, 1): "3b"}


def su3_cubed(lab):
    """Antisymmetrised SU(3)^3 labels -> left-handed irreps {(r1, r2, r3): n} (n > 0 part)."""
    cur = Counter(lab)
    for r in POS:
        nxt = Counter(cur)
        for key, n in cur.items():
            nxt[tuple(a - b for a, b in zip(key, r, strict=True))] -= n
        cur = Counter({k: v for k, v in nxt.items() if v})
    out = {tuple(NAME[k[2 * i:2 * i + 2]] for i in range(3)): v for k, v in cur.items()
           if all(x >= 0 for x in k)}
    return {k: v for k, v in out.items() if v > 0}


def run(order):
    out, _, _, total, g1 = spectrum(build(order), order, ORDER_THREE)
    lin, gs = anomaly(total, g1)
    lab = Counter()
    for sector in out.values():
        lab.update(sector)
    return lin, gs, su3_cubed(lab)


def test_order_three_is_vector_like():
    lin, gs, content = run(3)
    assert gs == 0 and lin == 0
    assert content == {}


@pytest.mark.skipif(os.environ.get("STRINGS4D_SLOW") != "1",
                    reason="about 2 min or more on a loaded machine (STRINGS4D_SLOW=1)")
def test_order_two_has_no_trinification_family():
    lin, gs, content = run(2)
    assert gs == 0 and lin == 0
    assert content == {("3b", "3b", "3"): 1, ("3b", "3", "3"): 1, ("3", "1", "3b"): 6}
    for i in range(3):                       # cubic anomaly of each SU(3)
        cubic = sum(n * (3 if r[(i + 1) % 3] != "1" else 1) * (3 if r[(i + 2) % 3] != "1" else 1)
                    * {"3": 1, "3b": -1, "1": 0}[r[i]] for r, n in content.items())
        assert cubic == 0
