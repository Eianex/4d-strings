"""Cross-project shared core of the Alpöge Lean release (uses ``lean_decls``).

For every project under ``<root>/Arithmetic/`` it computes the dependency cone of every
published statement (the declarations of each ``Statements/*Proved*.lean`` file) and then

* the declarations in the cone of **every** statement of **every** project (by full name,
  which works because the obfuscation map is global);
* for each declaration, in how many statement cones it appears;
* a ranking of the structures/classes/defs of the common cone by fan-in.

Usage::

    python math-tools/shared_core.py math/alpoge-arithmetic [--out FILE] [--strict]
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lean_decls  # noqa: E402

KEY = [
    "w357961.v747052", "w357961.w924590", "w357961.w322504", "w357961.w560912",
    "w357961.w919496", "w357961.w694147", "w357961.w903466", "w357961.v767560",
    "w357961.w058570", "w357961.v746865", "w357961.v622112", "w357961.w877358",
    "w357961.w585380", "w357961.w904492.w143928", "w357961.w080701.w926984",
    "w357961.w904492.w775528", "w357961.w811547", "w357961.v827334", "w357961.w378748",
    "w357961.w560388.w846893.w317477", "w439130.v285448",
]


def analyse(root: Path, projects: list[str] | None = None, strict: bool = False) -> dict:
    base = root / "Arithmetic"
    names = projects or sorted(p.name for p in base.iterdir() if p.is_dir())
    per_stmt: dict[str, set[str]] = {}
    kinds: dict[str, str] = {}
    files: dict[str, dict[str, str]] = {}
    headers: dict[str, str] = {}
    fan_in: Counter = Counter()
    for name in names:
        proj = lean_decls.load_project(base / name / "src")
        for f, roots in proj.statement_roots().items():
            c = proj.cone(roots, strict=strict)
            per_stmt[f"{name}:{f.removeprefix('Statements.')}"] = c
            for n in c:
                d = proj.decls[n]
                kinds.setdefault(n, d.kind)
                headers.setdefault(n, d.header[:300])
                files.setdefault(n, {})[name] = d.file
                refs = d.refs - d.weak if strict else d.refs
                fan_in.update(r for r in refs if r in c)
        print(f"{name}: {len(proj.decls)} decls, {len(proj.statement_roots())} statements",
              file=sys.stderr)
    counts: Counter = Counter()
    for c in per_stmt.values():
        counts.update(c)
    total = len(per_stmt)
    common = sorted(n for n, k in counts.items() if k == total)
    ranked = sorted(
        (n for n in common if kinds[n] in ("structure", "class", "def", "abbrev")),
        key=lambda n: -fan_in[n],
    )
    return {
        "strict": strict,
        "statements": {k: len(v) for k, v in sorted(per_stmt.items())},
        "n_statements": total,
        "common": common,
        "common_ranked": [
            {"name": n, "kind": kinds[n], "fan_in": fan_in[n], "files": files[n],
             "header": headers[n]}
            for n in ranked
        ],
        "key_membership": {
            n: sorted(k for k, c in per_stmt.items() if n in c) for n in KEY
        },
        "near_common": [
            {"name": n, "in": k, "kind": kinds[n], "fan_in": fan_in[n]}
            for n, k in counts.most_common()
            if total * 0.8 <= k < total and kinds[n] in ("structure", "class", "def", "abbrev")
        ][:400],
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("root")
    ap.add_argument("--out", default="local/shared_core.json")
    ap.add_argument("--projects", nargs="*")
    ap.add_argument("--strict", action="store_true", help="ignore suffix-guessed references")
    a = ap.parse_args(argv)
    if hasattr(os, "nice"):
        os.nice(10)
    res = analyse(Path(a.root), a.projects, a.strict)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(res, indent=1, ensure_ascii=False))
    print(res["n_statements"], "statements;", len(res["common"]), "declarations common to all")
    for r in res["common_ranked"][:60]:
        print(f"{r['fan_in']:7d} {r['kind']:10s} {r['name']}")
    for n, stmts in res["key_membership"].items():
        print(f"{len(stmts):3d}/{res['n_statements']} {n}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
