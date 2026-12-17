"""core-58 (R934): rerun the core-55 cancellation-vacuum search (scripts/core55_search.py) with
the literature selection rules of core_fiftyeight ("lit") instead of the repository H rule.

    python scripts/core58_search.py P50a 6 20000 local/core58/search_P50a_d6.json lit 0 [seed]

Same arguments as core55_search.py; only the catalogue changes (core_fiftyeight.catalogue).
"""

import importlib.util
import sys
from pathlib import Path

from strings4d import core_fiftyeight as c58
from strings4d import core_fiftyfive as c55

_spec = importlib.util.spec_from_file_location(
    "core55_search", Path(__file__).with_name("core55_search.py"))
search = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(search)


def _catalogue(cx, dmax, rules="lit", **_):
    return c58.catalogue(cx.name, dmax, 3, rules)


if __name__ == "__main__":
    search.m.catalogue = _catalogue          # the module object is core_fiftyfive
    assert search.m is c55
    a = sys.argv
    search.main(a[1], int(a[2]), int(a[3]), a[4], a[5], int(a[6]),
                int(a[7]) if len(a) > 7 else 55)
