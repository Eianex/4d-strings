# ruff: noqa: E501
"""M8 = 28:666 (entry 129 of index_audit.json): fields, exact labels, trialities and the isometry, for the m8_* scripts.

Input written by det192_filters_fields.py dump, det192_filters_scan.py and m8_isometry.py, in the folder M8_DIR (default /tmp/m8-exact).
"""

import json
import os
import pickle
from pathlib import Path

import det192_filters_fields as ff
import det192_filters_scan as fs
import det192_tests_rules as ru
import numpy as np

DIR = Path(os.environ.get("M8_DIR", "/tmp/m8-exact"))
ENTRY = 129
NAME = {v: k for k, v in ff.KIND.items()}


class M8:
    def __init__(self):
        self.rec = pickle.load((DIR / "d" / f"{ENTRY}.pkl").open("rb"))
        self.g = g = fs.Group(self.rec)
        self.f = ff.fields(ru.Right(), ff.entries()[ENTRY])
        self.x = np.array([[int(t) for t in r] for r in g.x], np.int64)                 # pieces x 17; column 0 modulo 3
        self.w = np.array([int(t) for t in g.w], np.int64)
        self.lab = np.array([g.to(r) for r in self.rec["lab"].tolist()], dtype=object).astype(np.int64)
        self.rlab = np.array([g.to([*map(int, r), *[0] * 9]) for r in self.rec["roots"]], dtype=object).astype(np.int64)
        assert g.div == [3] + [0] * 16
        self.trace = np.array([int(t) for t in g.trace], np.int64)
        self.kept = [z for z in json.loads((DIR / "scan.jsonl").read_text().splitlines()[0])["kept 3"] if z["class"] == "triality"]

    def phases(self, z, lab=None):
        """Phases modulo 3 of labels under a kept character."""
        lab = self.x if lab is None else lab
        return lab[:, z["on"]] @ np.array(z["chi"]) % z["p"]

    def neutral(self, z):
        q = self.phases(z)
        return [int(i) for i in self.g.one if q[i] == 0]

    def ids(self, name):
        t = NAME[name] if name in NAME else name
        return [i for i, u in enumerate(self.g.type) if u == t]

    def isometry(self):
        s = pickle.load((DIR / "iso.pkl").open("rb"))["sols"]
        assert len(s) == 1
        return s[0]
