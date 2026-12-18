"""Validate time, radiation moments and temperature for the z=19 surface survey."""
from hashlib import sha256
from math import fsum, isfinite
from pathlib import Path
import sys

from check_hot_background import A_RAD, C, YEAR
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import records, save


def verify(folder, run, start, end, nz, source=None):
    history = []
    if source:
        original = records(source/"diagnostics.csv")
    bath = A_RAD*54.5**4
    for i, raw in zip(range(start, end+1), records(folder/f"run{run}.csv"), strict=True):
        digest = raw.pop("sha256")
        r = {k: float(v) for k, v in raw.items()}
        check(all(map(isfinite, r.values())) and len(digest)==64, "Invalid measurement")
        check((i,nz,54.5,C*bath/4)==(r["step"],r["nz"],r["T"],r["incident"])
              and r["advection"]==-294748*bath and r["edge"]==0, "Changed boundary")
        check(0<r["f"]<=1 and r["comoving"]+r["advection"]+r["pressure"]==r["net"]
              and r["T_min"]>r["T"] and 0<=r["min_zone"]<=r["excess"] and r["min_ray"]>=0,
              "Check floor activity or flux")
        check(0<=r["outer_LW"]<=r["peak_LW"] and r["crossing_s"]>0, "Invalid spectrum or grid")
        if history:
            check(history[-1]["crossing_s"]==r["crossing_s"] and
                  elapsed(r, history[-1])>0, "Changed grid or clock order")
        if source:
            file = checkpoint(source,i)
            diag = next(original)
            check(sha256(file.read_bytes()).hexdigest()==digest and
                  all(float(diag[key])==r[key] for key in ("step","time_s","time_lo_s","nz"))
                  and float(diag["T_c"])==r["centre_K"], "Wrong checkpoint or clock")
            if run==100:
                check(float(diag["has_protostar"])==int(i>=576), "Unexpected flag history")
            if i in (start,159,310,311,576,1144,end):
                _,clock,s = read(file,precise=True)
                contrast = [fsum((e,-bath,lo))/bath for e,lo in zip(s["E_1"],s["ir_lo"],strict=True)]
                check(clock==(r["time_s"],r["time_lo_s"]) and min(s["T"])==r["T_min"]
                      and s["r"][-1]/C==r["crossing_s"] and r["min_zone"]==min(contrast)
                      and contrast[-1]==r["excess"] and s["F_1"][-1]==r["comoving"]
                      and s["u"][-1]*(r["f"]*s["E_1"][-1])==r["pressure"]
                      and r["peak_LW"]==max(s["E_3"]) and r["outer_LW"]==s["E_3"][-1],
                      "Independent HDF5 check failed")
        history.append(r)
    last = history[-1]
    if run==100:
        check(elapsed(last,history[310])>last["crossing_s"]>elapsed(last,history[311]),
              "Unexpected light travel bracket")
        print("Days after flag",elapsed(last,history[576])/86400)
    return dict(run=run, first=start, last=end, states=len(history), shells=nz,
                coldest_K=min(r["T_min"] for r in history),
                min_zone=min(r["min_zone"] for r in history),min_ray=min(r["min_ray"] for r in history),
                crossing_yr=last["crossing_s"]/YEAR, incident=last["incident"],net=last["net"],
                fraction=last["net"]/last["incident"],excess=last["excess"])


def elapsed(a,b):
    return fsum((a["time_s"],a["time_lo_s"],-b["time_s"],-b["time_lo_s"]))


if __name__=="__main__":
    folder,out,*sources = map(Path,sys.argv[1:])
    cases = [(100,0,1204,101),(101,0,281,137),(99,1059,1773,101)]
    save(out,[verify(folder,*case,path) for case,path in zip(cases,sources or [None]*3,strict=True)])
