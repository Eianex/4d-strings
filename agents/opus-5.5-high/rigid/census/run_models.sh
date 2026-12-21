#!/bin/bash
# sequential spectra runs, total budget $1 minutes, lattices in priority order
B=${1:-44}
start=$(date +%s)
for n in A8^3 E6^4 D16E8 D12^2 A17E7 A12^2 A15D9 D10E7^2 D8^3 D6^4 A11D7E6 A9^2D6 D4^6 A6^4 A7^2D5^2 A2^12 A1^24 A5^4D4 A4^6 A3^8; do
  now=$(date +%s); left=$(( B - (now - start) / 60 ))
  if [ $left -le 1 ]; then break; fi
  nice /home/ubuntu/work/4d-strings/local/.venv/bin/python agents/opus-5.5-high/rigid/census/models.py "$n" $left
done
