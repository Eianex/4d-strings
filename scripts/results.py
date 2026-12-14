#!/usr/bin/env python3
"""Result registry: stable IDs, dependencies and evidence for every result (docs/RESULTS.md).

    python scripts/results.py check [--junit FILE]   # validate results/registry.toml
    python scripts/results.py impact R004            # everything that depends on R004
    python scripts/results.py tree R012              # what R012 rests on
    python scripts/results.py list

`check` recomputes nothing. It verifies the registry statically:
- the schema, unique IDs and existing dependencies, with no cycles;
- that cited evidence exists: test functions, Lean theorems without `sorry`, files, references;
- that no active result rests on a retracted or refuted one without an explicit review.

With `--junit` (written by scripts/check.py) it also confirms that every cited test passed in the
same CI run. A skipped test is reported but does not fail the check.
"""
from __future__ import annotations

import re
import sys
import tomllib
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REGISTRY = ROOT / "results" / "registry.toml"

STATUSES = ("conjecture", "heuristic", "numerical", "symbolic", "formal", "literature")
STATES = ("active", "retracted", "refuted", "superseded")
DEAD = ("retracted", "refuted", "superseded")
REQUIRED = ("id", "title", "owner", "status", "state", "date")
ID_RE = re.compile(r"^R\d{3,}$")
REF_RE = re.compile(r"^(arXiv:\S+|doi:\S+|isbn:\S+|book:.+)$")


def load(path: Path = REGISTRY) -> dict[str, dict]:
    data = tomllib.loads(path.read_text(encoding="utf-8"))
    results: dict[str, dict] = {}
    for r in data.get("result", []):
        rid = r.get("id", "?")
        if rid in results:
            raise SystemExit(f"duplicate id {rid}")
        results[rid] = r
    return results


def _lean_decl(name: str) -> tuple[Path, str] | None:
    """Find `theorem|lemma <last component>` in a file under lean/ inside the right namespace."""
    parts = name.split(".")
    short, ns = parts[-1], ".".join(parts[:-1])
    pat = re.compile(rf"^\s*(?:private\s+)?(?:theorem|lemma)\s+{re.escape(short)}\b", re.M)
    for f in sorted((ROOT / "lean").rglob("*.lean")):
        if ".lake" in f.parts:
            continue
        text = f.read_text(encoding="utf-8")
        if pat.search(text) and (not ns or f"namespace {ns}" in text):
            return f, text
    return None


def _evidence_errors(rid: str, ev: str) -> list[str]:
    if ev.startswith("lean:"):
        found = _lean_decl(ev[5:])
        if not found:
            return [f"{rid}: Lean declaration not found: {ev}"]
        f, text = found
        if re.search(r"\bsorry\b", re.sub(r"--.*|/-.*?-/", "", text, flags=re.S)):
            return [f"{rid}: {f.relative_to(ROOT)} contains `sorry` ({ev})"]
        return []
    if REF_RE.match(ev):
        return []
    path, _, func = ev.partition("::")
    p = ROOT / path
    if not p.exists():
        return [f"{rid}: evidence file not found: {path}"]
    if func:
        last = func.split("::")[-1].split("[")[0]
        if not re.search(rf"^\s*def {re.escape(last)}\(", p.read_text(encoding="utf-8"), re.M):
            return [f"{rid}: test not found: {ev}"]
    return []


def _cycles(results: dict[str, dict]) -> list[str]:
    errors, state = [], {}

    def visit(rid: str, stack: list[str]) -> None:
        state[rid] = 1
        for d in results[rid].get("depends_on", []):
            if d not in results:
                continue
            if state.get(d) == 1:
                errors.append("dependency cycle: " + " -> ".join(stack + [rid, d]))
            elif d not in state:
                visit(d, stack + [rid])
        state[rid] = 2

    for rid in results:
        if rid not in state:
            visit(rid, [])
    return errors


def junit_outcomes(path: Path) -> dict[str, str]:
    """Map 'tests/file.py::test_name' (parametrisation stripped) to passed/skipped/failed."""
    out: dict[str, str] = {}
    for case in ET.parse(path).getroot().iter("testcase"):
        file = case.get("file") or case.get("classname", "").replace(".", "/") + ".py"
        name = case.get("name", "").split("[")[0]
        verdict = "passed"
        if case.find("skipped") is not None:
            verdict = "skipped"
        if case.find("failure") is not None or case.find("error") is not None:
            verdict = "failed"
        key = f"{file}::{name}"
        rank = {"failed": 2, "passed": 1, "skipped": 0}
        if rank[verdict] > rank.get(out.get(key, "skipped"), -1) or key not in out:
            out[key] = verdict
    return out


def check(results: dict[str, dict], junit: Path | None = None) -> tuple[list[str], list[str]]:
    errors, warnings = [], []
    outcomes = junit_outcomes(junit) if junit and junit.exists() else None
    for rid, r in results.items():
        missing = [k for k in REQUIRED if k not in r]
        if missing:
            errors.append(f"{rid}: missing fields {missing}")
            continue
        if not ID_RE.match(rid):
            errors.append(f"{rid}: id must look like R001")
        if r["status"] not in STATUSES:
            errors.append(f"{rid}: status must be one of {STATUSES}")
        if r["state"] not in STATES:
            errors.append(f"{rid}: state must be one of {STATES}")
        if r["state"] in DEAD and not r.get("reason"):
            errors.append(f"{rid}: a {r['state']} result needs a `reason`")
        if r["state"] == "superseded" and r.get("superseded_by") not in results:
            errors.append(f"{rid}: superseded_by must name an existing result")
        for d in r.get("depends_on", []) + r.get("survives", []):
            if d not in results:
                errors.append(f"{rid}: unknown result {d}")
        evidence = r.get("evidence", [])
        tests = [e for e in evidence if e.startswith("tests/") and "::" in e]
        if r["state"] == "active":
            runnable = [e for e in evidence if e.endswith(".py") or "::" in e]
            if r["status"] in ("numerical", "symbolic") and not runnable:
                errors.append(f"{rid}: {r['status']} result needs a test or script as evidence")
            if r["status"] == "formal" and not [e for e in evidence if e.startswith("lean:")]:
                errors.append(f"{rid}: formal result needs a `lean:` theorem as evidence")
            if r["status"] == "literature" and not [e for e in evidence if REF_RE.match(e)]:
                errors.append(f"{rid}: literature result needs arXiv:/doi:/isbn:/book: evidence")
            for d in r.get("depends_on", []):
                if d in results and results[d]["state"] in DEAD and d not in r.get("survives", []):
                    errors.append(f"{rid} rests on {results[d]['state']} {d}: review it, then "
                                  f"retract it or add \"{d}\" to `survives` with a note")
        for ev in evidence:
            errors += _evidence_errors(rid, ev)
        if outcomes is not None and r["state"] == "active":
            for t in tests:
                v = outcomes.get(t.split("[")[0])
                if v == "failed":
                    errors.append(f"{rid}: evidence test failed in this run: {t}")
                elif v != "passed":
                    why = v or "not collected"
                    warnings.append(f"{rid}: evidence test not run in this CI ({why}): {t}")
    errors += _cycles(results)
    return errors, warnings


def dependents(results: dict[str, dict], rid: str) -> list[str]:
    seen, todo = [], [rid]
    while todo:
        cur = todo.pop()
        for k, r in results.items():
            if cur in r.get("depends_on", []) and k not in seen:
                seen.append(k)
                todo.append(k)
    return sorted(seen)


def _line(r: dict) -> str:
    return f"{r['id']} [{r['status']}, {r['state']}] {r['title']} ({r['owner']})"


def main(argv: list[str]) -> int:
    cmd = argv[1] if len(argv) > 1 else "check"
    results = load()
    if cmd == "check":
        junit = Path(argv[argv.index("--junit") + 1]) if "--junit" in argv else None
        errors, warnings = check(results, junit)
        for w in warnings:
            print("warning:", w)
        for e in errors:
            print("error:", e)
        print(f"{len(results)} results, {len(errors)} errors, {len(warnings)} warnings")
        return 1 if errors else 0
    if cmd == "impact":
        rid = argv[2]
        deps = dependents(results, rid)
        print(f"If {rid} falls, these results must be reviewed ({len(deps)}):")
        for d in deps:
            print("  " + _line(results[d]))
        return 0
    if cmd == "tree":
        def show(rid: str, depth: int) -> None:
            print("  " * depth + _line(results[rid]))
            for d in results[rid].get("depends_on", []):
                show(d, depth + 1)
        show(argv[2], 0)
        return 0
    if cmd == "list":
        for r in results.values():
            print(_line(r))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
