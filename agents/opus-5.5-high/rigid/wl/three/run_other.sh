#!/bin/bash
# Sequential runs of other.py, one embedding per job (one heavy process at a time), 25 min cap.
# args: model:f,g[:limit] ...; logs other_<model>_<f><g>.log, records other_<model>_K2.pkl
# (the pkl is per model: rename after each job so embeddings do not overwrite each other).
cd "$(dirname "$0")"
export PYTHONPATH=$(cd ../../../../../src && pwd)
PY=/home/ubuntu/work/4d-strings/local/.venv/bin/python
for job in "$@"; do
  IFS=: read m e lim <<< "$job"
  tag=${m}_${e/,/}
  nice -n 10 timeout 1500 $PY other.py $m 2 "$e" ${lim:-20000} > other_${tag}.log 2>&1
  echo "exit $?" >> other_${tag}.log
  [ -f other_${m}_K2.pkl ] && mv other_${m}_K2.pkl other_${tag}.pkl
done
