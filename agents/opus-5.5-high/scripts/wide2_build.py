# ruff: noqa: E501
"""Build of the index of wide-2: the original a2cubed_wide_index.cs with a few hooks opened, plus wide2_index.cs.

Each replacement must match exactly once. None touches the calculation of charges or coefficients.
Also writes the case files with the automorphisms of L (wide2_symmetry.py).
Run: python FILE a2cubed_wide_index.cs OUT.exe CSC
"""

import subprocess
import sys
from pathlib import Path

HOOKS = [
    ("class Model {", "partial class Model {"),
    ("static class Program {", "static partial class Program {"),
    ("class Part { public double[] h, s;", "class Part { public Dictionary<string, Row> cut = new Dictionary<string, Row>(); public double[] h, s;"),
    ("class Row { public int n;", "class Row { public int[] glue, least; public int n;"),
    # rows of the quark filter
    ("for (int g = 0; g < 5; g++) for (e = 0; e < 2; e++) {\n            int j = HALF[g][0], k = HALF[g][1]; gNow = g;",
     "for (int g = 0; g < 5; g++) for (e = 0; e < 2; e++) for (side = quarks ? -1 : 1; side < 2; side += 2) {\n            int j = HALF[g][0], k = HALF[g][1]; gNow = g;"),
    ("for (int o = 0; o < orbits.Length; o++) for (int m = 0; m < (e == 0 ? orbits[o].Length : 1); m++) { Row r = e == 0 ? part[o].e0[m, g] : part[o].e1[g]; rows[depth] = r; rb[depth++] = orbits[o][m]; if (r.n == 0) empty = true; }",
     "empty = !Load(part, g);"),
    ("int u = rb[q]; rb[q] = rb[q - 1]; rb[q - 1] = u;", "int u = rb[q]; rb[q] = rb[q - 1]; rb[q - 1] = u; u = rb2[q]; rb2[q] = rb2[q - 1]; rb2[q - 1] = u;"),
    ("rowsN = e == 0 ? code.Length : fix.Length; Suffix();", "rowsN = e == 0 ? code.Length : fix.Length; if (quarks) Suffix2(); else Suffix();"),
    ("if (e == 0 && g > 0 && low[0] == 0)", "if (!quarks && e == 0 && g > 0 && low[0] == 0)"),
    ("weightF = half; if (least[0][0] <= target) Dfs(0, 0, 0, 0, 0, 0, 0); }", "weightF = half; if (least[0][0] <= target) Start(); }"),
    ("weightF = half * (w == 2 ? 1 : n); if (least[0][0] <= target) Dfs(0, 0, 0, 0, 0, 0, 0); }", "weightF = half * (w == 2 ? 1 : n); if (least[0][0] <= target) Start(); }"),
    # memory
    ("if (tabs.Count > 300) tabs.Clear();", "if (tabs.Count > 120) tabs.Clear();"),
    ("int m; if (!rest[i].TryGetValue(need, out m)) return false;", "if (rest[i] == null) return ReachFlags(i, fl); int m; if (!rest[i].TryGetValue(need, out m)) return false;"),
    ("class Cls { public double[] h, s; public long state; public int flag; }",
     "class Cls { public short[] raw; public double[] h { get { return Open(0); } set { Shut(0, value); } } public double[] s { get { return Open(22); } set { Shut(22, value); } } public long state; public int flag;\n"
     "        double[] Open(int a) { double[] x = new double[22]; for (int i = 0; i < 22; i++) x[i] = raw[a + i] / 432.0; return x; }\n"
     "        void Shut(int a, double[] x) { if (raw == null) raw = new short[44]; for (int i = 0; i < 22; i++) raw[a + i] = checked((short)Math.Round(432 * x[i])); } }"),
    # new modes
    ("if (draw) Draw(long.Parse(a[4])); else { Prepare(); Rec(0, goal, 0, gkey); }\n        Report(\"END\");",
     "if (wide2) { Setup(); Wide2(a); return; }\n        if (draw) Draw(long.Parse(a[4])); else { Prepare(); Rec(0, goal, 0, gkey); }\n        Report(\"END\");"),
    ("bool draw = a[0] == \"draw\";", "bool draw = a[0] == \"draw\", wide2 = !draw && a[0] != \"scan\";"),
    ("if (a.Length > 3) rng = new Random(int.Parse(a[3])); if (a.Length > 4 && !draw)", "if (a.Length > 3 && !wide2) rng = new Random(int.Parse(a[3])); if (a.Length > 4 && !draw && !wide2)"),
    ("if (end) { classes++; if (rng == null || rng.NextDouble() < frac) Visit(); }", "if (end) { classes++; if (Visitor != null) Visitor(); else if (rng == null || rng.NextDouble() < frac) Visit(); }"),
    ("pick[v] = k % nv; classes++; Visit();", "pick[v] = k % nv; classes++; if (Visitor != null) Visitor(); else Visit();"),
]  # fmt: skip


def main(src, out, csc):
    t = Path(src).read_text(encoding="utf8").replace("\r\n", "\n")
    for a, b in HOOKS:
        assert t.count(a) == 1, (t.count(a), a)
        t = t.replace(a, b)
    tmp = Path(out).with_suffix(".patched.cs")
    tmp.write_text(t, encoding="utf8")
    mine = Path(__file__).with_name("wide2_index.cs")
    subprocess.run([csc, "/nologo", "/o+", "/platform:x64", f"/out:{out}", str(tmp), str(mine)], check=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
