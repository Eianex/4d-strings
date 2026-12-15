#!/bin/bash
# Sequential vacuum scans (one heavy process at a time), 25 min cap each. args: model:tag[:emb]
cd "$(dirname "$0")"
export PYTHONPATH=$(cd ../../../../../src && pwd)
PY=/home/ubuntu/work/4d-strings/local/.venv/bin/python
for job in "$@"; do
  IFS=: read m tag e <<< "$job"
  nice -n 10 timeout 1500 $PY other_vac.py $m $tag 6 300 $e > other_vac_${tag}.log 2>&1
  echo "exit $?" >> other_vac_${tag}.log
done
