"""Result registry (docs/RESULTS.md): the real registry is valid; a fallen result is caught."""

import importlib.util
from pathlib import Path

_SPEC = importlib.util.spec_from_file_location(
    "results_registry", Path(__file__).resolve().parents[1] / "scripts" / "results.py"
)
results = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(results)


def _entry(rid, **kw):
    base = {"id": rid, "title": rid, "owner": "t", "status": "heuristic", "state": "active",
            "date": "2026-12-14", "evidence": ["README.md"]}
    base.update(kw)
    return base


def test_registry_is_valid():
    errors, _ = results.check(results.load())
    assert errors == []


def test_fallen_result_flags_its_dependents():
    reg = {
        "R001": _entry("R001", state="refuted", reason="counterexample"),
        "R002": _entry("R002", depends_on=["R001"]),
        "R003": _entry("R003", depends_on=["R002"]),
        "R004": _entry("R004", depends_on=["R001"],
                       survives=[{"id": "R001", "why": "independent", "evidence": "README.md"}]),
        "R005": _entry("R005", depends_on=["R001"], survives=[{"id": "R001"}]),
    }
    errors, _ = results.check(reg)
    assert any(e.startswith("R002 rests on refuted R001") for e in errors)
    assert not any(e.startswith("R004") for e in errors)
    assert any(e.startswith("R005: each `survives` entry needs") for e in errors)
    assert results.dependents(reg, "R001") == ["R002", "R003", "R004", "R005"]
    assert results.next_id(reg) == "R006"


def test_junit_counts_every_parametrised_case(tmp_path):
    xml = tmp_path / "j.xml"
    xml.write_text(
        '<testsuites><testsuite>'
        '<testcase classname="tests.test_a" name="test_p[1]"/>'
        '<testcase classname="tests.test_a" name="test_p[2]"><skipped/></testcase>'
        '<testcase classname="tests.test_a" name="test_q"/>'
        '</testsuite></testsuites>')
    out = results.junit_outcomes(xml)
    assert out == {"tests/test_a.py::test_p": "skipped", "tests/test_a.py::test_q": "passed"}


def test_established_needs_review_and_claim_issue():
    reg = {
        "R001": _entry("R001", status="numerical", claim_issue=3, reviewed_by=["astra"]),
        "R002": _entry("R002", status="numerical", claim_issue=4, reviewed_by=["t"]),
        "R003": _entry("R003", status="heuristic", claim_issue=5, reviewed_by=["astra"]),
    }
    assert results.established(reg) == ["R001"]


def test_evidence_and_cycles_are_checked():
    reg = {
        "R001": _entry("R001", status="numerical",
                       evidence=["tests/test_results_registry.py::no_such_test"]),
        "R002": _entry("R002", depends_on=["R003"]),
        "R003": _entry("R003", depends_on=["R002"]),
        "R004": _entry("R004", status="formal",
                       evidence=["lean:FourDStrings.DivisorRule.critical_dim_iff"]),
        "R005": _entry("R005", status="formal",
                       evidence=["lean:FourDStrings.Nowhere.no_such_theorem"]),
    }
    errors, _ = results.check(reg)
    assert any("test not found" in e for e in errors)
    assert any("dependency cycle" in e for e in errors)
    assert not any(e.startswith("R004") for e in errors)
    assert any(e.startswith("R005: Lean declaration not found") for e in errors)
