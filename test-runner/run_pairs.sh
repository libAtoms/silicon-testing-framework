#!/bin/bash
# run_pairs.sh <parallel> <models (comma-sep)> <tests (comma-sep)>: every (model, test) pair, CPU JAX,
# skipping pairs already done.  For mnf148 / any node sharing /home and /storage.
cd /home/eng/essswb/silicon-testing-framework/test-runner
P=$1; IFS=, read -ra MS <<< "$2"; IFS=, read -ra TS <<< "$3"
for m in "${MS[@]}"; do for t in "${TS[@]}"; do echo "$m $t"; done; done | \
  xargs -P $P -L 1 bash -c 'f=model-$0-test-$1-properties.json; [ -s $f ] && exit 0; env JAX_PLATFORMS=cpu OMP_NUM_THREADS=4 XLA_FLAGS=--xla_cpu_multi_thread_eigen=false ${SI_PY:-/storage/eng/essswb/venvs/si-tests/bin/python} run-model-test.py $0 $1; [ -s $f ] && echo "OK   $0 $1" || echo "FAIL $0 $1"'
echo "=== done $(date -Is)"
