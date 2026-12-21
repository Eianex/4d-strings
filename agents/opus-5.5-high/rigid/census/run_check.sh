#!/bin/bash
# one process per lattice, sequential
for n in "$@"; do
  timeout 900 nice /home/ubuntu/work/4d-strings/local/.venv/bin/python agents/opus-5.5-high/rigid/census/check_niemeier.py "$n" 2>&1 | grep --line-buffered -v -E "Warn|stack size" | tail -1
done
