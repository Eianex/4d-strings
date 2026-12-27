#!/bin/sh
# One content after another, one process at a time (task wide2-chosen). Run in agents/opus-5.5-high:  sh scripts/wide2_chosen_run.sh WORKDIR KEY SEEDS SECONDS [AMP RULE]
# WORKDIR holds KEY.pkl (allorders_labels.py) and KEY.tCHAR.pkl (e62f_set_rules.py); results go to data/wide2_chosen_KEY.jsonl
W=$1; K=$2; S=$3; T=$4; shift 4
for f in $W/$K.t*.pkl; do
  c=$(basename $f .pkl); c=${c##*.t}
  $PY scripts/wide2_chosen.py zeros $W/$K.pkl $f $c 8 $S 100000 $T data/wide2_chosen_$K.jsonl "$@" >> $W/$K.zeros.log 2>&1
done
echo done $K >> $W/chain.log
