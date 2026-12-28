# ruff: noqa: E402, E501, I001
r"""Focused checks of the task m15-degree78 (seconds).

1. stored values: every closed value agrees with the mean of its integrals.
2. four twist fields: every piece against the genus 0 formula at small x, the three channels at the same points (3 and 4 untwisted fields); 32.0 x 24.0 68.0 69.0 118.0 vanishes point by point.
3. the exact zero 90.1 x 12.0 40.0 41.0 56.1 59.1 80.0 100.0: T = 0 modulo 7, 13 (19 in another ordering).
4. the two products asked by m15-flavour: orderings without pieces.
Run: python FILE FIELDS LABELS CACHE
"""

import json
import sys

import m15_exact_coefficients as mx

mx.register()
import m1_m4_vacuum as mv
import m12_higher as mh
import m15_degree78_four_twist as ft
import m15_degree78_rule as mr
import numpy as np
from generic_count_zeros import Rule


def main(fields, labels, cache):
    for r in json.loads((mx.rx.DATA / "m15_degree78_values.json").read_text())["rows"]:
        if r["closed value"] is not None:
            m, s = r["mean of the integrals"]
            assert abs(m - r["r"]) < 4 * s, r
    print("closed values and integrals agree")
    ru, c = Rule(fields, cache), mv.Model(labels).c
    amp = ru.amp
    form = ft.form_of(amp)
    rng = np.random.default_rng(2)
    for o, e in (((138, 139, 86, 100), (1, 20, 235)), ((100, 54, 48, 137), (6, 103, 211)), ((66, 100, 86, 100), (1, 20, 195, 235))):
        ts = ft.terms(form, o, e, 16.0)
        x = 1e-5 * np.exp(2j * np.pi * rng.random(3))
        ys = [x * (2 + rng.normal(size=3) + 1j * rng.normal(size=3)) for _ in e]
        a = max(np.abs(f.value(f.channel("abcd"), ft.geometry(x, ys)) / f.sew0(x, ys) - 1).max() for _, f in ts)
        x, ys = 0.4 + 0.5j + 0.2 * rng.normal(size=6), [0.5 + 0.4 * rng.normal(size=6) + 0.6j * rng.normal(size=6) for _ in e]
        z = [ft.correlator(ts, x, ys, k) for k in range(3)]
        b = max(np.abs(z[1] / z[0] - 1).max(), np.abs(z[2] / z[0] - 1).max())
        print("four twist fields", o, e, "genus 0", f"{a:.1e}", "channels", f"{b:.1e}")
        assert a < 5e-3 and b < 2e-2
    ts = ft.terms(form, (48, 139, 240, 138), (47,), 14.0)
    x, y = np.array([0.3 + 0.2j, 0.6 - 0.7j]), np.array([1.2 + 0.4j, -0.5 + 0.3j])
    top = max(np.abs(w * ft.correlator([(1, f)], x, [y])).max() for w, f in ts)
    assert top > 0 and np.abs(ft.correlator(ts, x, [y])).max() < 1e-9 * top
    print("32.0 x 24.0 68.0 69.0 118.0: pieces cancel point by point")

    def ids(f, v):
        return tuple(sorted(ru.at[tuple(c.q[c.name.index(z)].tolist())][0] for z in (f, *v.split())))

    os = sorted(mh.orders(amp, ids("90.1", "12.0 40.0 41.0 56.1 59.1 80.0 100.0"), 12), key=lambda o: len(mh.pieces(amp, o)))
    r = mr.rational(mr.setup(amp, os[0]), (7, 13))
    print("90.1:", r)
    assert r[0] == 0 and len(r[1]) == 2
    for f, v in (("88.0", "41.0 68.0 80.0 103.0 104.0 113.0"), ("117.0", "41.0 80.0 87.0 100.0")):
        n = [len(mh.pieces(amp, o)) for o in mh.orders(amp, ids(f, v), 100)]
        print(f, v, "pieces by ordering", n)
        assert 0 in n
    print("all passed")


if __name__ == "__main__":
    main(*sys.argv[1:])
