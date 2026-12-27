from pathlib import Path
from runpy import run_path

orbit = run_path(str(Path(__file__).resolve().parents[1] / "agents/astra/scripts/source_orbit.py"))


def test_complete_orbit_signs():
    assert orbit["bounds"]((1, 2, 3, 4, 5, 6, 7)) == (15105910642784786723, 15105910642784789243)
    assert orbit["bounds"]((3, 11, 13, 73, 76, 79, 96)) == (
        -232765817653338707664,
        -232765817653338705144,
    )


def test_gaussian_signs():
    assert orbit["gaussian"]([1] * 20) > 0
    assert (
        orbit["gaussian"]([50, 1, 50, 50, 1, 1, 1, 1, 50, 1, 1, 50, 1, 50, 1, 1, 50, 50, 50, 1]) < 0
    )


def test_integrated_edge_signs():
    assert orbit["integrate_first"]([1] * 19) > 0
    assert (
        orbit["integrate_first"]([50, 1, 1, 1, 50, 1, 1, 1, 50, 50, 1, 1, 1, 1, 50, 50, 1, 1, 1])
        < 0
    )
