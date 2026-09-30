#!/bin/bash
# usage: run_full_test.sh BIN TAG  -- runs a test binary to completion (no watchdog) and records wall time
cd /Users/anyuzhe/PycharmProjects/GeoSlopeTunnelStudio/rocksolver/build/native-release/perf_20260930
s=$(date +%s)
./$1 > $2.log 2>&1
rc=$?
echo "$1 rc=$rc wall=$(( $(date +%s)-s ))s" > $2.summary
