#!/bin/bash
# usage: run_tests.sh TAG   -- runs both native test binaries with a 120 s watchdog each
cd /Users/anyuzhe/PycharmProjects/GeoSlopeTunnelStudio/rocksolver/build/native-release
for t in rocksolver_tests rocksolver_stage5_smrm_biot_tests; do
  s=$(date +%s)
  ./$t > perf_20260930/$1_$t.log 2>&1 &
  pid=$!
  ( sleep 120; kill $pid 2>/dev/null ) &
  wd=$!
  wait $pid; rc=$?
  kill $wd 2>/dev/null
  echo "$t rc=$rc wall=$(( $(date +%s)-s ))s" >> perf_20260930/$1_tests.summary
done
echo DONE >> perf_20260930/$1_tests.summary
