"""Tables of notes/nosusy-unif.md (R370-R374): needed thresholds and predictions vs M_S.

Author: opus-5.5-high (2026-12-16).
Usage: python scripts/nosusy_unif_table.py  (~16 min on one busy CPU; two-loop fits dominate)
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import nosusy_unif as N  # noqa: E402

SCALES = (1e3, 1e4, 1e6, 1e8, 1e10, 1e12, 1e14, 1e16, 1e30)


def label(m):
    return "sin SUSY" if m > 1e20 else f"10^{round(__import__('math').log10(m))}"


def main():
    print("| M_S | M_cuerda | x 1L | y 1L | x 2L | y 2L | sin2 1L | a_s 1L | sin2 2L | a_s 2L |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for m in SCALES:
        r1, r2 = N.string_match(5 / 3, m), N.string_match(5 / 3, m, two_loop=True)
        p1, p2 = N.predict(5 / 3, m), N.predict(5 / 3, m, two_loop=True)
        print(f"| {label(m)} | {r1['m_string']:.2e} | {r1['x']:.2f} | {r1['y']:.2f} | "
              f"{r2['x']:.2f} | {r2['y']:.2f} | {p1['sin2']:.4f} | {p1['alpha_s']:.3f} | "
              f"{p2['sin2']:.4f} | {p2['alpha_s']:.3f} |")
    print()
    print("| M_S | k* 1L | y 1L | a_s(k*) 1L | k* 2L | y 2L | a_s(k*) 2L |")
    print("|---|---|---|---|---|---|---|")
    for m in SCALES:
        k1, k2 = N.ky_star(m), N.ky_star(m, two_loop=True)
        p1 = N.predict(k1["k_y"], m)
        p2 = N.predict(k2["k_y"], m, two_loop=True)
        print(f"| {label(m)} | {k1['k_y']:.4f} | {k1['y']:.2f} | {p1['alpha_s']:.3f} | "
              f"{k2['k_y']:.4f} | {k2['y']:.2f} | {p2['alpha_s']:.3f} |")
    print()
    print("| modelo | k_Y | M_S | x | y | X_2 | X_3 | en el cono |")
    print("|---|---|---|---|---|---|---|---|")
    for mod in (N.P2, N.K53_NEW, N.R327_19_9, N.R327_8_3):
        for m in (1e3, 1e10, 1e30):
            for tl in (False, True):
                r = N.string_match(float(mod.k_y), m, two_loop=tl)
                f = N.fit_planes(mod, r["x"], r["y"])
                ex = "" if f["residual"] < 1e-9 else f" (resto {f['residual']:.1f})"
                print(f"| {mod.name} | {mod.k_y} | {label(m)} {'2L' if tl else '1L'} | "
                      f"{r['x']:.2f} | {r['y']:.2f} | {f['X2']:.2f} | {f['X3']:.2f}{ex} | "
                      f"{'sí' if f['in_cone'] else 'no'} |")


if __name__ == "__main__":
    main()
