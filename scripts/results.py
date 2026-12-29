#!/usr/bin/env python3
"""Result registry: stable IDs, dependencies and evidence for every result (docs/RESULTS.md).

    python scripts/results.py check [--junit FILE] [--lean]   # validate results/registry.toml
    python scripts/results.py impact R004                     # everything that depends on R004
    python scripts/results.py tree R007                       # what R007 rests on
    python scripts/results.py established                     # results that meet the bar
    python scripts/results.py list
    python scripts/results.py next                            # the next free ID

`check` recomputes nothing. It verifies:
- the schema, unique IDs, existing dependencies and no cycles;
- that cited evidence exists (test functions, Lean declarations, files, references);
- that no active result rests on a fallen one, unless that dependency is listed in `survives`
  with a reason and verifiable evidence.

Two options read the GitHub Actions run (.github/workflows/ci.yml) that has just happened:
- `--junit FILE` checks that every cited test passed in that run, including every parametrised
  case. A test that fails, is skipped or was not collected is an error, unless the result lists
  it in `slow_evidence`.
- `--lean` (after `lake build`) asks Lean for the axioms of every cited declaration. It is an
  error if a declaration is unknown or depends on `sorryAx` or on any non-standard axiom.
"""
from __future__ import annotations

import re
import subprocess
import sys
import tempfile
import tomllib
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REGISTRY = ROOT / "results" / "registry.toml"

STATUSES = ("conjecture", "heuristic", "numerical", "symbolic", "formal", "literature")
STRONG = ("numerical", "symbolic", "formal", "literature")
STATES = ("active", "retracted", "refuted", "superseded")
DEAD = ("retracted", "refuted", "superseded")
REQUIRED = ("id", "title", "owner", "status", "state", "date")
LISTS = ("depends_on", "evidence", "assumptions", "reviewed_by", "slow_evidence", "survives")
ID_RE = re.compile(r"^R\d{3,}$")
REF_RE = re.compile(r"^(arXiv:\S+|doi:\S+|isbn:\S+|book:.+)$")
STANDARD_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def load(path: Path = REGISTRY) -> dict[str, dict]:
    data = tomllib.loads(path.read_text(encoding="utf-8"))
    results: dict[str, dict] = {}
    for r in data.get("result", []):
        rid = r.get("id", "?")
        if rid in results:
            raise SystemExit(f"duplicate id {rid}")
        results[rid] = r
    return results


def _lean_declared(name: str) -> bool:
    """Quick static pre-check: some file under lean/ declares the last component of `name`."""
    short = name.split(".")[-1]
    pat = re.compile(rf"^\s*(?:@\[[^\]]*\]\s*)?(?:private\s+|protected\s+)?"
                     rf"(?:theorem|lemma|def|abbrev)\s+(?:\S+\.)?{re.escape(short)}\b", re.M)
    return any(pat.search(f.read_text(encoding="utf-8"))
               for f in (ROOT / "lean").rglob("*.lean") if ".lake" not in f.parts)


def _evidence_errors(rid: str, ev: str) -> list[str]:
    if ev.startswith("lean:"):
        return [] if _lean_declared(ev[5:]) else [f"{rid}: Lean declaration not found: {ev}"]
    if REF_RE.match(ev):
        return []
    path, _, func = ev.partition("::")
    p = ROOT / path.split("#")[0]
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
    """Map 'tests/file.py::test' to failed / skipped / passed over all its parametrised cases."""
    rank = {"passed": 0, "skipped": 1, "failed": 2}
    out: dict[str, str] = {}
    for case in ET.parse(path).getroot().iter("testcase"):
        file = case.get("file") or case.get("classname", "").replace(".", "/") + ".py"
        key = f"{file}::{case.get('name', '').split('[')[0]}"
        verdict = "passed"
        if case.find("skipped") is not None:
            verdict = "skipped"
        if case.find("failure") is not None or case.find("error") is not None:
            verdict = "failed"
        if rank[verdict] >= rank.get(out.get(key, "passed"), 0):
            out[key] = verdict
    return out


def lean_axioms(names: list[str]) -> dict[str, set[str] | None]:
    """Ask Lean (`#print axioms`, one run) which axioms each declaration uses; None if unknown."""
    if not names:
        return {}
    src = "import FourDStrings\n" + "".join(f"#print axioms {n}\n" for n in names)
    with tempfile.NamedTemporaryFile("w", suffix=".lean", delete=False) as f:
        f.write(src)
    res = subprocess.run(["lake", "env", "lean", f.name], cwd=ROOT / "lean",
                         capture_output=True, text=True)
    Path(f.name).unlink(missing_ok=True)
    text = res.stdout + res.stderr
    out: dict[str, set[str] | None] = {}
    for n in names:
        q = re.escape(n)
        if re.search(rf"'{q}' does not depend on any axioms", text):
            out[n] = set()
        elif m := re.search(rf"'{q}' depends on axioms: \[(.*?)\]", text, re.S):
            out[n] = {a.strip() for a in m.group(1).split(",")}
        else:
            out[n] = None
    return out


def check(results: dict[str, dict], junit: Path | None = None,
          lean: bool = False) -> tuple[list[str], list[str]]:
    errors, warnings = [], []
    outcomes = junit_outcomes(junit) if junit and junit.exists() else None
    if junit and outcomes is None:
        errors.append(f"JUnit report not found: {junit}")
    lean_names: dict[str, list[str]] = {}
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
        for k in LISTS:
            if k in r and not isinstance(r[k], list):
                errors.append(f"{rid}: `{k}` must be a list")
        if r["state"] in DEAD and not r.get("reason"):
            errors.append(f"{rid}: a {r['state']} result needs a `reason`")
        if r["state"] == "superseded" and r.get("superseded_by") not in results:
            errors.append(f"{rid}: superseded_by must name an existing result")
        survives = {}
        for s in r.get("survives", []):
            if not isinstance(s, dict) or not all(s.get(k) for k in ("id", "why", "evidence")):
                errors.append(f"{rid}: each `survives` entry needs `id`, `why` and `evidence`")
                continue
            survives[s["id"]] = s
            errors += _evidence_errors(rid, s["evidence"])
        for d in r.get("depends_on", []) + list(survives):
            if d not in results:
                errors.append(f"{rid}: unknown result {d}")
        evidence = r.get("evidence", [])
        slow = set(r.get("slow_evidence", []))
        tests = [e for e in evidence if e.startswith("tests/") and "::" in e]
        if r["state"] == "active":
            runnable = [e for e in evidence if e.endswith(".py") or "::" in e]
            if r["status"] in ("numerical", "symbolic") and not runnable:
                errors.append(f"{rid}: {r['status']} result needs a test or script as evidence")
            if r["status"] == "formal" and not [e for e in evidence if e.startswith("lean:")]:
                errors.append(f"{rid}: formal result needs a `lean:` declaration as evidence")
            if r["status"] == "literature" and not [e for e in evidence if REF_RE.match(e)]:
                errors.append(f"{rid}: literature result needs arXiv:/doi:/isbn:/book: evidence")
            for d in r.get("depends_on", []):
                if d in results and results[d]["state"] in DEAD and d not in survives:
                    errors.append(f"{rid} rests on {results[d]['state']} {d}: review it, then "
                                  f"make it fall too or add {d} to `survives` with why + evidence")
            lean_names[rid] = [e[5:] for e in evidence if e.startswith("lean:")]
        for ev in evidence:
            errors += _evidence_errors(rid, ev)
        if outcomes is not None and r["state"] == "active":
            for t in tests:
                v = outcomes.get(t.split("[")[0], "not collected")
                if v == "passed":
                    continue
                msg = f"{rid}: evidence test {v} in this run: {t}"
                if t in slow and v == "skipped":
                    warnings.append(msg + " (listed in slow_evidence)")
                else:
                    errors.append(msg)
    if lean:
        names = sorted({n for ns in lean_names.values() for n in ns})
        axioms = lean_axioms(names)
        for rid, ns in lean_names.items():
            for n in ns:
                ax = axioms.get(n)
                if ax is None:
                    errors.append(f"{rid}: Lean could not check `#print axioms {n}`")
                elif "sorryAx" in ax:
                    errors.append(f"{rid}: {n} depends on sorry")
                elif ax - STANDARD_AXIOMS:
                    extra = sorted(ax - STANDARD_AXIOMS)
                    errors.append(f"{rid}: {n} uses non-standard axioms {extra}")
    errors += _cycles(results)
    return errors, warnings


def established(results: dict[str, dict]) -> list[str]:
    """Active, strong evidence, a claim issue, and a reviewer other than the owner.

    The open-challenge and `resolved:accepted` conditions live on GitHub (docs/RESULTS.md).
    """
    return [rid for rid, r in results.items()
            if r.get("state") == "active" and r.get("status") in STRONG and r.get("claim_issue")
            and [x for x in r.get("reviewed_by", []) if x != r.get("owner")]]


def dependents(results: dict[str, dict], rid: str) -> list[str]:
    seen, todo = [], [rid]
    while todo:
        cur = todo.pop()
        for k, r in results.items():
            if cur in r.get("depends_on", []) and k not in seen:
                seen.append(k)
                todo.append(k)
    return sorted(seen, key=lambda i: int(i[1:]))


def next_id(results: dict[str, dict]) -> str:
    nums = [int(k[1:]) for k in results if ID_RE.match(k)]
    return f"R{(max(nums) if nums else 0) + 1:03d}"


def _line(r: dict, est: set[str] = frozenset()) -> str:
    mark = ", established" if r["id"] in est else ""
    return f"{r['id']} [{r['status']}, {r['state']}{mark}] {r['title']} ({r['owner']})"


def main(argv: list[str]) -> int:
    cmd = argv[1] if len(argv) > 1 else "check"
    results = load()
    est = set(established(results))
    if cmd == "check":
        junit = Path(argv[argv.index("--junit") + 1]) if "--junit" in argv else None
        errors, warnings = check(results, junit, lean="--lean" in argv)
        for w in warnings:
            print("warning:", w)
        for e in errors:
            print("error:", e)
        print(f"{len(results)} results ({len(est)} established), {len(errors)} errors, "
              f"{len(warnings)} warnings")
        return 1 if errors else 0
    if cmd == "impact":
        deps = dependents(results, argv[2])
        print(f"If {argv[2]} falls, these results must be reviewed ({len(deps)}):")
        for d in deps:
            print("  " + _line(results[d], est))
        return 0
    if cmd == "tree":
        def show(rid: str, depth: int) -> None:
            print("  " * depth + _line(results[rid], est))
            for d in results[rid].get("depends_on", []):
                show(d, depth + 1)
        show(argv[2], 0)
        return 0
    if cmd in ("list", "established"):
        for r in results.values():
            if cmd == "list" or r["id"] in est:
                print(_line(r, est))
        return 0
    if cmd == "next":
        print(next_id(results))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
