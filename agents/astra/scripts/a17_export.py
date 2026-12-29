import json
from pathlib import Path

import numpy as np
from relations13_a17 import FULL, MASS, SIZES, W
from relations13_vacuum import CO, NAMES, G


def export():
    def sparse(t):
        i = np.nonzero(t)
        assert not np.any(t.imag) and np.all(t.real == t.real.astype(int))
        return [*t.shape], np.column_stack((*i, t[i].real.astype(int))).tolist()

    assert all(CO[t] == 1 for t in FULL)
    i = np.nonzero(G)
    data = dict(
        neutral=NAMES,
        shape={k: 3 * int(np.prod([int(j[0]) for j in v])) for k, v in SIZES.items()},
        W=W,
        mass=MASS,
        tensors={t: sparse(a) for t, (_, a) in FULL.items()},
        generators=np.column_stack((*i, G[i].real, G[i].imag)).tolist(),
    )
    Path("agents/astra/a17_input.json").write_text(json.dumps(data, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    export()
