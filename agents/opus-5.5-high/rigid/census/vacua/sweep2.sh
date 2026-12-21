#!/bin/bash
# K = 2 faces, one embedding class per process (each capped at 30 min by run.sh)
cd "$(dirname "$0")"
./run.sh hyp_A64_2_K2_e0_log.txt hyp.py A64_2 2 20000 0
./run.sh hyp_A54D4_24_K2_e1_log.txt hyp.py A54D4_24 2 20000 1
./run.sh hyp_A11D7E6_28_K2_e0_log.txt hyp.py A11D7E6_28 2 20000 0
./run.sh hyp_A54D4_24_K2_e0_log.txt hyp.py A54D4_24 2 20000 0
./run.sh hyp_A64_2_K2_e1_log.txt hyp.py A64_2 2 20000 1
