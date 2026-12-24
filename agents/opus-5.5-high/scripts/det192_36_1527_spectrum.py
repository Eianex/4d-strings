"""Tests 1 and 2 for the models of data/det192_36_1527_model.json with the code of det192-check.

Needs det192_check_spectrum.py and det192_check_breaking.py (local-det192-check 6b4c56fa) on the
path. `spectrum`: only test 1 (and the embedding). `all`: also the D-flat point.
Run: PYTHONPATH=src;X python FILE {spectrum|all} MODEL ...
"""

import json
import sys
from collections import Counter
from pathlib import Path

import det192_check_breaking as br
import det192_check_spectrum as sp

DATA = Path(__file__).resolve().parents[1] / "data"
sp.DATA = DATA / "det192_36_1527_model.json"


def spectrum(name):
    m = sp.Model(name)
    tot = m.summary()
    bad, size, t, _, _ = sp.anomalies(m, tot)
    print(name, "| Z6-I class", sp.in_class(name), "| V^2", m.v2, "| paths closed", m.tests,
          f"worst {m.worst:.1e} | plane orbit errors {m.err3:.1e} {m.again3:.1e}")
    # vectors: r = (+-1, 0, 0, 0); every sector, charged (states) and with p = 0 (neutral)
    vec = Counter(k for p, r, f, k, n in m.states for _ in range(n) if not f and r[0] == 1)
    flat = [(tuple(map(str, r)), n) for r, f, n in m.neutral if n and not f]
    print("  gravitini per helicity", m.gravitini, "| fermions = bosons", m.susy,
          "| charged vectors by sector", dict(vec), "| right states with p_L = oscillator", flat)
    by = Counter()
    for (_, k), n in m.left.items():
        by[k] += n
    print("  roots", len(m.roots), sp.algebra(m.roots), "| left-handed fields", sum(tot.values()),
          "by sector", dict(sorted(by.items())))
    print(f"  cubic anomaly tensor: error {bad:.1e}, largest entry {size:.3f}, |T| {t:.3f}")
    em = br.Embedding(m)
    print("  Y on the six half roots", em.on_halves, "| levels", *map(str, em.levels),
          "| F in L'", em.f_in, "F.V", em.fv, "F^2", em.f2)
    w = Counter()
    for p, n in tot.items():
        w[em.label(p)] += n
    adj = Counter(em.label(r) for r in m.roots)
    adj[0, 0, 0, 0] += 22
    content, gauge = br.decompose(w), br.decompose(adj)
    print("  net", {br.NAMES.get(t, str(t)): n for t, n in br.net(content).items()},
          "exactly three", br.net(content) == br.FAMILY)
    q = {(t[3] + 3 * t[2] + 2 * (t[0] + 2 * t[1])) % 6 for t in w}
    print("  charge integral, massless", q == {0}, "| extras before", br.show(content))
    eaten = Counter(gauge)
    for t in ((1, 1, 0, 0), (0, 0, 2, 0), (0, 0, 0, 0)):
        eaten[t] -= 1
    after = Counter(content)
    after.subtract(eaten)
    print("  extras after", br.show({t: n for t, n in after.items() if n}), "| none negative",
          min(after.values()) >= 0, flush=True)


if __name__ == "__main__":
    print("fermion identity, error", f"{sp.check_fermions():.1e}")
    for name in sys.argv[2:]:
        spectrum(name)
        if sys.argv[1] == "all":
            r = br.check(name)
            (DATA / f"det192_36_1527_vev_{name.replace(':', '_')}.json").write_text(
                json.dumps(r, indent=0))
