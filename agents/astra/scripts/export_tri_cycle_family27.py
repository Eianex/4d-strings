"""Export the R5012 character from the pinned Opus B module until dev is integrated."""
import json
from argparse import ArgumentParser
from pathlib import Path

from strings4d.opus_b_trinification import k_y, spectrum_27


def character():
    result = []
    for block, y, t in spectrum_27():
        assert int(6*y) == 6*y and int(2*t) == 2*t
        result.append((block, int(2*t), int(6*y)))
    assert k_y(3, 3) == 5
    return sorted(result)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    target = parser.parse_args().output
    target.write_text(json.dumps(character()) + "\n")
