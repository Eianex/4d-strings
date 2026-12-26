# ruff: noqa
"""New spanning-set rows against the dense kernel of `slots`, on random component monomials of zero hidden weight."""
import sys
import numpy as np
import e62f_set_rules as R
R.guard(190)
for K in sys.argv[1:]:
    c = R.Content(f"../../local/ao/{K}.pkl", 0)
    big = [j for j in range(len(c.comp)) if len(c.d["mult"][c.comp[j][0]]["high"]) > 1]
    rng = np.random.default_rng(3)
    def dense(k, labs, m):
        mono, b = c.slots(k, labs)
        return b[mono[m]] if m in mono else None
    new = c.row
    n = same = yes = 0
    tries = 0
    while n < 400 and tries < 400000:
        tries += 1
        f = sorted(rng.choice(big, size=int(rng.integers(4, 8))).tolist())
        if c.hidden[f].sum(0).any():
            continue
        c.row = new; a = c.product(f)
        c.row = dense; b = c.product(f)
        n += 1; same += a == b; yes += a
    print(K, "monomials of zero weight", n, "same answer", same, "with an invariant", yes, f"{R.memory():.0f} MB", flush=True)
