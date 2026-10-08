#!/bin/bash
# run_set.sh <model> <parallel> <test...>: each test via run-model-test.py, CPU JAX, skipping finished ones
cd /home/eng/essswb/silicon-testing-framework/test-runner
M=$1; P=$2; shift 2
printf "%s\n" "$@" | xargs -P $P -I{} env JAX_PLATFORMS=cpu OMP_NUM_THREADS=4 /storage/eng/essswb/venvs/si-tests/bin/python run-model-test.py $M {}
for t in "$@"; do f=model-$M-test-$t-properties.json; [ -s $f ] && echo "OK   $t" || echo "FAIL $t"; done
