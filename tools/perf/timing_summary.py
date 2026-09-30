#!/usr/bin/env python3
"""Summarize ROCK_TIMING_LOG files from the timing variant (diagnostic). usage: python3 script log [log ...]
log columns: step,time_s,coupling_iters,mech_calls,cycles_of_last_mech_call,t_flow_predictor,t_fluid_solve,t_mechanical,t_step_total"""
import sys, statistics as st
print('%-24s %5s %8s %8s %6s %8s %8s %9s %7s'%('run','steps','med s/st','max s/st','iters','s/call','cyc/call','us/cycle','mech%'))
for f in sys.argv[1:]:
    rows=[list(map(float,l.split(','))) for l in open(f) if l.strip()]
    if not rows: print(f,'(empty)'); continue
    tot=[r[8] for r in rows]; calls=sum(r[3] for r in rows); mech=sum(r[7] for r in rows)
    cyc=st.mean(r[4] for r in rows); spc=mech/max(calls,1)
    print('%-24s %5d %8.2f %8.2f %6.1f %8.3f %8.0f %9.0f %6.1f%%'%(f.split('/')[-1][2:-4][:24],len(rows),st.median(tot),max(tot),st.mean(r[2] for r in rows),spc,cyc,1e6*spc/cyc,100*mech/sum(tot)))
