#!/usr/bin/env python3
"""Local CI (owner direction, 2026-12-12: GitHub Actions is disabled for this repository).

Run from the repository root, with the environment loaded (`source scripts/env.sh`), on the
clean commit you are about to push or merge:

    python scripts/check.py            # all five checks
    python scripts/check.py --fast     # skip the slow Lean build (not enough before a merge)

All checks must pass. Paste the printed summary (commit ID + pytest result) into the PR.
"""
import subprocess
import sys
from pathlib import Path

JUNIT = Path("local/ci/pytest-junit.xml")
CHECKS = [
    ("immutable files", ["sha256sum", "-c", "--quiet", ".github/immutable.sha256"], None),
    ("ruff", [sys.executable, "-m", "ruff", "check", "."], None),
    ("pytest", [sys.executable, "-m", "pytest", "-q", f"--junitxml={JUNIT}"], None),
    ("lean", ["lake", "build"], "lean"),
    # Result registry (docs/RESULTS.md): static checks plus "every cited test passed in this run".
    ("results", [sys.executable, "scripts/results.py", "check", "--junit", str(JUNIT), "--lean"],
     None),
]


def main() -> int:
    fast = "--fast" in sys.argv
    JUNIT.parent.mkdir(parents=True, exist_ok=True)
    JUNIT.unlink(missing_ok=True)
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()  # noqa: E501
    dirty = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no"],
                           capture_output=True, text=True).stdout.strip()
    if dirty:
        print("warning: uncommitted changes; the result does not certify a commit")
    summary, ok = [], True
    for name, cmd, cwd in CHECKS:
        if fast and name == "lean":
            summary.append(f"{name}: skipped (--fast)")
            continue
        if fast and name == "results":
            cmd = cmd[:-1]  # no Lean axiom check without a fresh `lake build`
        print(f"== {name}: {' '.join(cmd)}", flush=True)
        res = subprocess.run(cmd, cwd=cwd, capture_output=name == "pytest", text=True)
        if name == "pytest":
            sys.stdout.write(res.stdout[-3000:])
            tail = [line for line in res.stdout.splitlines() if line.strip()]
            summary.append(f"{name}: {tail[-1] if tail else 'no output'}")
        else:
            summary.append(f"{name}: {'ok' if res.returncode == 0 else 'FAILED'}")
        ok &= res.returncode == 0
    print(f"\nLocal CI on {commit}{' (dirty)' if dirty else ''}:")
    for line in summary:
        print(f"  - {line}")
    print("ALL PASSED" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
