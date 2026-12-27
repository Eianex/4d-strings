"""Runs a program of z3xz6-yukawas on A8: `a8_run.py MODULE [ARGS]` (task a8-vacua)."""

import importlib
import sys

import a8_model  # noqa: F401  (registers A8)

if __name__ == "__main__":
    mod, fn, *arg = sys.argv[1:]
    getattr(importlib.import_module(mod), fn)(*arg)
