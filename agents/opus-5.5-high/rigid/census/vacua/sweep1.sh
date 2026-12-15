#!/bin/bash
cd "$(dirname "$0")"
for t in A54D4_24 A64_2 A11D7E6_28 A11D7E6_28b; do ./run.sh hyp_${t}_K1_log.txt hyp.py $t 1 20000; done
