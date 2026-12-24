"""Classify every published Alpöge statement against the "absolute штука" synthesis.

Part 9 of the one-definition series (``notes/math/one-definition-part9.md``).  Uses only the
source-text parser ``lean_decls`` (no Lean is built).  For each ``Statements/*Proved*.lean``
file of each project under ``<root>/Arithmetic`` it records, with the **strict** parser
(suffix-guessed field references dropped):

* the size of the dependency cone;
* for each ingredient of the synthesis (``PIECES``), whether it is in the cone and the length
  of a shortest strict dependency path from the published theorem to it;
* the *bridge*: the first declaration on the shortest path to the absolute model that lies in a
  shared namespace (``w439130`` arithmetic library, ``w357961`` model library), i.e. where the
  statement-specific proof enters the common machinery;
* topic keywords of the readable statement file (Mathlib names are not obfuscated);
* ``uses``: how many declarations **outside** the model library touch each interface (model,
  degree, Frobenius, Witt, ``star``, ground model) directly;
* ``dominators``: the declarations on every strict path from the statement to the absolute model,
  and the ``funnels`` among them (the Witt zero lemma with explicit bounds, explicit abc);
* ``symplectic``: declarations whose signature mentions the symplectic group (Siegel theta laws).

A statement **fits fully** when its cone contains a "before" (the ground model built from the
deep input, or the absolute model), an "after" (the Frobenius datum, the Witt reduction
machinery, or the descent route of ``project-zeros``) and a "price" (the abstract ``star``, or
the degree with its slope inequality).  It fits **partly** when one of the three is missing and
**not at all** when two or more are.  This is a statement about cone membership, an
over-approximation of use (see ``lean_decls``); paths make it sharper but are not proofs of use.

Usage::

    python math-tools/shtuka_classify.py math/alpoge-arithmetic [--out local/shtuka_classify.json]
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lean_decls  # noqa: E402

# readable name -> obfuscated full name (readings from parts 1-3; `heuristic` meanings)
PIECES = {
    "deep_input": "w357961.w026558",  # mod-1 crossing-pairs rigidity (part 3 §1)
    "ground_model": "w357961.v827334",  # before: ground model (part 1)
    "construction": "w357961.w811547",  # ground model -> absolute model (part 1)
    "absolute_model": "w357961.v746865",  # before: the integer object with all its reductions
    "frobenius": "w357961.w904492.w143928",  # after: Frobenius datum x -> x^q
    "frob_limit": "w357961.w080701.w926984",  # after: Frobenius limit
    "witt_generic": "w357961.w560388.w846893.w317477",  # after: generic Witt vector
    "witt_zero": "w439130.v285448",  # after: Witt-coordinate zero lemma
    "star": "w357961.w988133",  # price: the abstract star axiom
    "degree": "w357961.v622112",  # budget: the degree (Arakelov height)
    "degree_exists": "w357961.w378748",  # budget: every absolute model has a degree
    "gaussian": "w357961.w585380",  # size: Gaussian law (CLT)
    "cat0": "w357961.v767560",  # size: CAT(0) cone of filtrations
}
BEFORE = ("ground_model", "absolute_model")
AFTER = ("frobenius", "witt_generic", "witt_zero")
PRICE = ("star", "degree_exists")
SHARED = ("w439130.", "w357961.")

TOPICS = {
    "elliptic": r"EllipticCurve|WeierstrassCurve|jInv|minDisc",
    "abelian/symplectic": r"[Ss]ymplectic|AbelianVariet|Siegel",
    "number field": r"NumberField|IsGalois|ClassGroup|ringOfIntegers|𝓞",
    "polynomial": r"Polynomial|MvPolynomial",
    "recurrence": r"LinearRecurrence|recurrence|Skolem",
    "radical/abc": r"radical|Radical|primeFactors",
    "height": r"[Hh]eight|logHeight|mahler",
    "L-function/zeros": r"LSeries|riemannZeta|zeta|Artin|Dedekind",
    "combinatorics": r"Finset\.card|card|sumset|\+ᵥ|pointwise",
    "surface/BMY": r"Chern|chern|Surface|canonical",
}


# families of the model library, for "which interface does statement-level code touch"
FAMILIES = {
    "model": ("w357961.v746865",),
    "degree": ("w357961.v622112", "w357961.w378748"),
    "frobenius": ("w357961.w904492", "w357961.w080701"),
    "witt": ("w357961.w560388", "w439130.v285448"),
    "star": ("w357961.w988133", "w403962.v823908.w988133"),
    "ground": ("w357961.v827334", "w357961.w016441", "w357961.w039973"),
}
# master theorems most statements funnel through (part 9 §1.4)
MASTERS = {
    "w439130.w041746": "zero lemma",          # v285448 holds with explicit bounds (projects 02-12)
    "w439130.w873140.w794403": "zero lemma",  # the same statement in project-11/03
    "w439130.w873140.v942309": "abc",         # abc and explicit abc over ℚ
}


def _family(name: str) -> str | None:
    for k, pre in FAMILIES.items():
        if any(name == p or name.startswith(p + ".") for p in pre):
            return k
    return None


def interface_uses(proj, cone: set[str]) -> dict[str, int]:
    """For each family, how many declarations **outside** the model library ``w357961`` refer to
    it directly (strict references): what the statement-level code actually touches."""
    out = dict.fromkeys(FAMILIES, 0)
    for n in cone:
        if n.startswith("w357961."):
            continue
        d = proj.decls[n]
        for k in {_family(x) for x in d.refs - d.weak} - {None}:
            out[k] += 1
    return out


def dominators(proj, cone: set[str], main: str, target: str) -> list[str]:
    """Declarations that lie on **every** strict dependency path main → target (dominator chain),
    from main to target. Empty if the target is not in the cone."""
    import networkx as nx
    if target not in cone:
        return []
    g = nx.DiGraph()
    for n in cone:
        d = proj.decls[n]
        for x in (d.refs - d.weak) | ({d.parent} if d.parent else set()):
            if x in cone:
                g.add_edge(n, x)
    h = g.subgraph(nx.ancestors(g, target) | {target})
    idom = nx.immediate_dominators(h, main)
    chain = [target]
    while chain[-1] != main:
        chain.append(idom[chain[-1]])
    return chain[::-1]


def symplectic_count(proj, cone: set[str]) -> int:
    """Declarations outside the model library whose signature mentions the symplectic group
    (Siegel theta transformation laws: the weight-½ square-root multiplier)."""
    return sum(1 for n in cone if not n.startswith("w357961.")
               and re.search(r"[Ss]ymplectic", proj.decls[n].header))


def statement_text(src: Path, proved: str) -> str:
    """Readable statement file for ``Statements.XProved[A-Z]*``."""
    base = re.sub(r"Proved[A-Z]*$", "", proved.removeprefix("Statements."))
    f = src / "Statements" / f"{base}.lean"
    return f.read_text(encoding="utf-8") if f.exists() else ""


def classify_one(proj, roots: list[str]) -> dict:
    cone = proj.cone(roots, strict=True)
    main = roots[-1]  # the ``w765667`` theorem that closes the statement
    have = {k: (v in cone) for k, v in PIECES.items()}
    dist = {}
    for k, v in PIECES.items():
        if have[k]:
            pth = proj.path(main, v, strict=True)
            dist[k] = len(pth) - 1 if pth else None
    bridge = None
    pth = proj.path(main, PIECES["absolute_model"], strict=True) if have["absolute_model"] else None
    if pth is None and have["ground_model"]:
        pth = proj.path(main, PIECES["ground_model"], strict=True)
    if pth:
        for n in pth[1:]:
            if n.startswith(SHARED):
                bridge = n
                break
    b = any(have[k] for k in BEFORE)
    a = any(have[k] for k in AFTER)
    p = any(have[k] for k in PRICE)
    missing = [name for name, ok in (("before", b), ("after", a), ("price", p)) if not ok]
    fit = "full" if not missing else ("partial" if len(missing) == 1 else "none")
    dom = dominators(proj, cone, main, PIECES["absolute_model"])
    return {
        "uses": interface_uses(proj, cone),
        "dominators": dom,
        "funnels": sorted({MASTERS[n] for n in dom if n in MASTERS}),
        "symplectic": symplectic_count(proj, cone),
        "cone": len(cone),
        "have": have,
        "dist": dist,
        "bridge": bridge,
        "path_to_model": pth,
        "fit": fit,
        "missing": missing,
    }


def topics(text: str) -> list[str]:
    return [k for k, rx in TOPICS.items() if re.search(rx, text)]


def analyse(root: Path, projects: list[str] | None = None) -> dict:
    base = root / "Arithmetic"
    names = projects or sorted(p.name for p in base.iterdir() if p.is_dir())
    out: dict[str, dict] = {}
    for name in names:
        src = base / name / "src"
        proj = lean_decls.load_project(src)
        for f, roots in sorted(proj.statement_roots().items()):
            r = classify_one(proj, roots)
            r["topics"] = topics(statement_text(src, f))
            out[f"{name}:{f.removeprefix('Statements.')}"] = r
        print(name, file=sys.stderr)
        del proj
    return out


def summary(res: dict) -> dict:
    """Counts by fit, both per Proved file and per published statement (best file wins)."""
    order = {"full": 0, "partial": 1, "none": 2}
    per_stmt: dict[str, str] = {}
    for k, r in res.items():
        stmt = re.sub(r"Proved[A-Z]*$", "", k.split(":", 1)[1])
        if stmt not in per_stmt or order[r["fit"]] < order[per_stmt[stmt]]:
            per_stmt[stmt] = r["fit"]
    files = {f: sum(1 for r in res.values() if r["fit"] == f) for f in order}
    stmts = {f: sum(1 for v in per_stmt.values() if v == f) for f in order}
    return {"files": files, "statements": stmts, "per_statement": per_stmt}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("root")
    ap.add_argument("--out", default="local/shtuka_classify.json")
    ap.add_argument("--projects", nargs="*")
    a = ap.parse_args(argv)
    if hasattr(os, "nice"):
        os.nice(10)
    res = analyse(Path(a.root), a.projects)
    s = summary(res)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps({"files": res, "summary": s}, indent=1, ensure_ascii=False))
    short = {"deep_input": "D", "absolute_model": "M", "frobenius": "F", "witt_zero": "W",
             "star": "*", "degree_exists": "d"}
    for k, r in res.items():
        flags = "".join(c if r["have"][p] else "." for p, c in short.items())
        dd = " ".join(f"{short.get(p, p[:2])}{r['dist'][p]}" for p in short if p in r["dist"])
        u = r["uses"]
        print(f"{k:52s} {r['cone']:6d} {flags} {r['fit']:7s} {dd:24s} "
              f"model={u['model']} degree={u['degree']} frob={u['frobenius']} "
              f"witt={u['witt']} star={u['star']} funnels={r['funnels']} "
              f"sympl={r['symplectic']}")
    print(json.dumps({"files": s["files"], "statements": s["statements"]}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
