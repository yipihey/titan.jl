#!/usr/bin/env python3
"""mgsum.py <rundir>: gate-5 numbers of a PRINTEVERY=1 MG window (perf.csv): accepted steps, dt median/min/max, simulated time, Newton failures (fail_tr+fail_bdf delta), wall."""
import csv,sys,statistics as S
r=list(csv.DictReader(open(sys.argv[1]+"/perf.csv")))
dts=[float(x["dt_s"]) for x in r[1:]]
print("rows",len(r),"accepted",len(dts),"dt_median %.4g dt_min %.4g dt_max %.4g t_sim %.4g s"%(S.median(dts),min(dts),max(dts),sum(dts)),
 "fail_tr",int(r[-1]["fail_tr"])-int(r[0]["fail_tr"]),"fail_bdf",int(r[-1]["fail_bdf"])-int(r[0]["fail_bdf"]),"wall_s",r[-1]["wall_s"])
