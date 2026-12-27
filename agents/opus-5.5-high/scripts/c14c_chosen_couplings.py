# ruff: noqa: E501
"""Exact cubic and quartic coefficients of W for C14C91A0588D (task c14c-chosen): the program of chosen_551d_couplings.py (higher_couplings for zero and two twist
fields, twist_phase for four) with the content changed. No state of this content has a left oscillator, so no term is left without a value.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE fields OUT.pkl | python FILE quartic FIELDS.pkl OUT.json
"""

import sys
from pathlib import Path

import b565_top_rule_couplings as bc
import chosen_551d_couplings as cc

KEY = bc.KEY = cc.KEY = "C14C91A0588D"


def quartic(path, out):
    cc.quartic(path, out)
    p = Path(out)
    p.write_text(p.read_text().replace("551D40AD725A", KEY))


if __name__ == "__main__":
    {"fields": bc.fields, "quartic": quartic}[sys.argv[1]](*sys.argv[2:])
