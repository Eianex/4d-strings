# ruff: noqa: E501
r"""wide-check-all: lr_check_engine.py (local-lr-check @ 546701dc) with one extension, registered under its own name.

The original refuses an involution nu that acts on an E6 block with the diagram automorphism (cases 6 and 14 of a2cubed_wide.json, where nu exchanges two E6
blocks with sign -1). Two lines of the constructor change: the assertion, and the permutation of the six simple roots, (0 5)(2 4) in the numbering of `cartan`.
In every case used the E6 blocks with sign -1 are exchanged, never sent to themselves; that is asserted, because `left` treats only A2 there.
"""

import importlib.util
import sys

spec = importlib.util.find_spec("lr_check_engine")
src = open(spec.origin, encoding="utf8").read()
OLD = ['assert case["sign"][i] == 1 or k == "2"', 'e if case["sign"][i] == 1 else e[::-1]']
NEW = ['assert case["sign"][i] == 1 or k == "2" or case["perm"][i] != i', 'e if case["sign"][i] == 1 else e[::-1] if k == "2" else e[[5, 1, 4, 3, 2, 0]]']
for a, b in zip(OLD, NEW, strict=True):
    assert src.count(a) == 1
    src = src.replace(a, b)
mod = importlib.util.module_from_spec(spec)
exec(compile(src, spec.origin, "exec"), mod.__dict__)
c = mod.cartan("6")
assert (c[[5, 1, 4, 3, 2, 0]][:, [5, 1, 4, 3, 2, 0]] == c).all()
sys.modules["lr_check_engine"] = mod
