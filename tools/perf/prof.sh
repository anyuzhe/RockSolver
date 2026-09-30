#!/bin/bash
# usage: prof.sh BIN OUTFILE   (profiles 8 s of a 20-layer run)
cd /Users/anyuzhe/PycharmProjects/GeoSlopeTunnelStudio/rocksolver/build/native-release/perf_20260930
./$1 0.0125 0.5 20 120000 1e-12 1e-7 1e-14 1 /dev/null -100000 83916 1 /dev/null 1.0 > /dev/null 2>&1 &
PID=$!
sleep 3
sample $PID 8 -file $2 > /dev/null 2>&1
kill $PID
python3 - "$2" <<'PY'
import sys,re
t=open(sys.argv[1]).read().split('Sort by top of stack')[1].split('Binary Images')[0].strip().splitlines()[1:]
rows=[]
for l in t:
    m=re.match(r'\s*(.*?)\s+\(in [^)]*\)\s+(\d+)\s*$',l) or re.match(r'\s*(.*?)\s+(\d+)\s*$',l)
    if m: rows.append((int(m.group(2)),m.group(1)[:100]))
tot=sum(r[0] for r in rows)
for n,name in sorted(rows,reverse=True)[:14]: print('%5.1f%% %s'%(100*n/tot,name))
PY
