import json
from collections import Counter
from pathlib import Path

DATA = Path(__file__).parent / "data" / "front_b44_scan.json"


def test_r5017_escape_sector_matches_front_b44_scan():
    """R5017 on the front-b-44 data: in all 96 D1 = 3 cosets of <theta> x <k>, theta k carries no
    charges, and every theta^2 k charge has norm 1/3 (the only class -t sector with left norm
    1/3)."""
    data = json.loads(DATA.read_text(encoding="utf-8"))
    entries = [e for lst in data["theta2k"].values() for e in lst]
    assert len(entries) == 96
    assert all(e["tk"] == 0 for e in entries)
    norms = Counter(tuple(e["norms"]) for e in entries)
    assert set(norms) <= {("1/3",), ()}
    assert norms[("1/3",)] == 48
    assert data["involutions"] == {"count": 1, "is_w_cubed": True}
