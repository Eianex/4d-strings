# ruff: noqa: E501
# isort: skip_file
r"""wide_check_all.py for contents with a colour sextet pair (task wide2b); every other test is unchanged.

cubic() of wide_check.py picks u by the colour weight (0, -1) and 6Y = -4. A conjugate sextet (0, 2) with 6Y = -4 has that weight too, once, so cubic() stops at its own assertion.
Here one state of weight (0, -1) is dropped for each extremal weight (-2, 0) one colour root below it, with the same sector and the same hidden charge: those belong to sextets.
If a true u shared sector and charges with a sextet the two could not be told apart: that is asserted not to happen. The assertion of cubic() stays on.
Run: python FILE WIDE2.json KEY FIELDS.json OUT.jsonl      (as wide_check_all.py; same PYTHONPATH and WIDE)
"""

import ctypes
import resource
import sys
from collections import Counter
from types import SimpleNamespace

import wide_check_all as wa  # must come before wide_check
import wide_check as wc

plain = wc.cubic


def cubic(c):
    lab, s = c.lab.tolist(), c.sign
    a = [int(x) for x in c.a]
    key = lambda st, k=0: (tuple(int(x) + k * y for x, y in zip(st["q"], a, strict=True)), tuple(st["g"]))  # noqa: E731
    six = Counter(key(st, s) for st, z in zip(c.st, lab, strict=True) if z == [-2 * s, 0, 0, -4 * s])
    if not six:
        return plain(c)
    is_u = [z == [0, -s, 0, -4 * s] for z in lab]
    have = Counter(key(st) for st, u in zip(c.st, is_u, strict=True) if u)
    assert all(have[k] == n for k, n in six.items()), "a u shares its charges with a sextet"
    keep = [i for i, st in enumerate(c.st) if not (is_u[i] and key(st) in six)]
    r = plain(SimpleNamespace(sign=s, st=[c.st[i] for i in keep], lab=c.lab[keep], irreps=c.irreps))
    return r | {"states of weight (0, -1) left out as parts of a sextet": len(c.st) - len(keep)}


wc.cubic = cubic
if not hasattr(ctypes, "windll"):  # Linux: peak memory of the process, in MB
    wc.memory = lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024

if __name__ == "__main__":
    wa.main(*sys.argv[1:])
