# ruff: noqa: E501, E741
r"""Colour test of M43: do D = 0 and the cubic F terms force coloured pairs to the string scale?  b_plus_l_colour.Setting.forced on the parity of m43_proton.py  (task m43-proton, step 2)

Run: python FILE OUT.json WINDOW.json
"""
import itertools
import json
import sys

from m43_proton import String

if __name__ == "__main__":
    S = String(sys.argv[2])
    s = S.s
    on = set(s.on) - set(S.kill)
    s.on = sorted(on)
    s.W = [t for t in s.W if set(t) <= on]
    for t in S.cub:
        for i, j, k in itertools.permutations(t):
            if k in on and tuple(s.col[i]) == (1, 0) and tuple(s.col[j]) == (-1, 0) and s.t3[i] in (0, 1) and s.t3[j] == -s.t3[i] and s.odd[i] == s.odd[j]:
                s.mass.setdefault((int(i), int(j)), set()).add(int(k))
    o = s.forced()
    print(o)
    json.dump(o, open(sys.argv[1], "w"), separators=(",", ":"), default=int)
