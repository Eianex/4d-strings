#!/usr/bin/env python3
"""Check immutable files by default. Full local checks require explicit owner request."""
import subprocess
import sys

CHECKS = [
    ("immutable files", ["sha256sum", "-c", "--quiet", ".github/immutable.sha256"], None),
    ("ruff", [sys.executable, "-m", "ruff", "check", "."], None),
    ("pytest", [sys.executable, "-m", "pytest", "tests", "-q"], None),
    ("lean", ["lake", "build"], "lean"),
]


def main() -> int:
    if "--full" not in sys.argv:
        return subprocess.call(CHECKS[0][1])
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()  # noqa: E501
    dirty = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no"],
                           capture_output=True, text=True).stdout.strip()
    if dirty:
        print("warning: uncommitted changes; the result does not certify a commit")
    summary, ok = [], True
    for name, cmd, cwd in CHECKS:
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
