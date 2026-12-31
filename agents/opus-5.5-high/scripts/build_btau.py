# ruff: noqa: E501
"""build-btau: bottom against tau, both born with three values in the one-top-rule class  (report build-btau.md)

need      : the ratio y_b / y_tau wanted at the string scale (only the top large), before any coefficient is computed
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_btau.py <command>
"""

import sys

import numpy as np


def need():
    import build_topbottom as tb
    c = 2**0.5
    for ms in (1e6, 1e8):
        t0, off = tb.share_from_higgs(c, ms)
        ref = None
        for name, kw, share in (("central", {}, t0), ("m_b + 0.006", {"mb": 4.192}, t0), ("alpha_s + 0.0009", {"a3": .1189}, t0), ("alpha_s - 0.0009", {"a3": .1171}, t0),
                                ("tan b = 1.5 fixed", {}, 1.5), ("tan b = 3 fixed", {}, 3.), ("tan b = 10 fixed", {}, 10.),
                                ("string scale / 3", {"M": 5.27e17 * .7 / 3}, t0)):
            tb.LAST.clear()                                              # `fall` may stop before y_b settles when it starts from an old solution
            for _ in range(3):
                r = tb.fall(c, ms, share, **kw)
            assert abs(r["bottom"] / kw.get("mb", tb.MB) - 1) < 1e-4 and abs(r["tau"] / tb.MTAU - 1) < 1e-4
            t, b, e = r["y at string"]
            ref = ref or b / e
            print(f"m_S {ms:.0e} {name:20s} tan b {share:6.3f} Higgs off {off:+.1f} top {r['top']:6.1f} M {r['M']:.2e} | y_t {t:.4f} y_b {b:.5f} y_tau {e:.5f} | y_b/y_tau {b / e:.4f} ({b / e / ref - 1:+.1%})  y_t/y_b {t / b:.0f} y_t/y_tau {t / e:.0f} y_b/g {b / r['g']:.5f} y_tau/g {e / r['g']:.5f}", flush=True)
        gl, hi = tb.eps_unit(r)
        print(f"   superpartner threshold of the bottom, all masses equal: {gl + hi:.4f} tan b = {(gl + hi) * t0:.3f} of y_b at most")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
