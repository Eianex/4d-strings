# ruff: noqa: E501
"""Build of the index of wide-2 with one change: `full CASE OUT SECONDS SEED FROM:TO` visits the classes whose random number lies in [FROM, TO),
so pieces with one seed are disjoint random samples (task wide-20). Needs wide2_build.py and wide2_index.cs of local-wide-2 in one folder.
Run: python FILE WIDE2_FOLDER a2cubed_wide_index.cs OUT.exe CSC
"""

import sys
from pathlib import Path

HOOKS = [
    ("if (a.Length > 5) frac = double.Parse(a[5]);", 'if (a.Length > 5) { string[] ft = a[5].Split(\':\'); from = double.Parse(ft[0]); frac = double.Parse(ft[1]); }'),
    ("if (rng != null && canon && rng.NextDouble() >= frac) return;", "if (rng != null && canon) { double u = rng.NextDouble(); if (u < from || u >= frac) return; }"),
    ("static void Shifts(", "static double from = 0;\n    static void Shifts("),
]  # fmt: skip


def main(folder, src, out, csc):
    text = Path(folder, "wide2_index.cs").read_text(encoding="utf8")
    for a, b in HOOKS:
        assert text.count(a) == 1, a
        text = text.replace(a, b)
    here = Path(out).resolve().parent
    (here / "wide2_index.cs").write_text(text, encoding="utf8")
    build = here / "wide2_build.py"  # it takes wide2_index.cs from its own folder
    build.write_text(Path(folder, "wide2_build.py").read_text(encoding="utf8"), encoding="utf8")
    sys.path.insert(0, str(here))
    import wide2_build

    wide2_build.main(src, out, csc)


if __name__ == "__main__":
    main(*sys.argv[1:])
