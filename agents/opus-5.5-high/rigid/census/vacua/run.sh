#!/bin/bash
# usage: run.sh LOG script args...   (nice'd, 30-min cap)
export CENSUS_PKL=/tmp/claude-1001/-home-ubuntu--t3-worktrees-4d-strings-t3-4a3105fd-253220a6b5fb1eae/718f4a26-9b94-4662-810c-2b946414d07d/scratchpad/pkl
export PYTHONPATH=/home/ubuntu/.t3/worktrees/4d-strings/t3-4a3105fd-253220a6b5fb1eae/src
cd "$(dirname "$0")"
log=$1; shift
timeout 1800 nice -n 10 /home/ubuntu/work/4d-strings/local/.venv/bin/python "$@" > "$log" 2>&1
