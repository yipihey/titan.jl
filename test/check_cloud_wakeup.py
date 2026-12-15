"""Check Titan's convective growth limiter against archived Eulerian faces.

Usage: python3 -B test/check_cloud_wakeup.py RUN PREFIX CONVECTION_CSV FIRST LAST
"""
import csv
import math
from pathlib import Path
import sys
import tomllib

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_boundary_work import records
from cloud_step_limits import state
from cloud_prefix import pinned_provenance


def wakeup(previous,current,w_floor):
    """Mirror _convective_wakeup_dt_cap. Face i is shell i's outer edge."""
    old=max(previous["w"][1:-1])
    new=max(current["w"][1:-1])
    if new<=1.5*max(old,1e-10):
        return math.inf,None
    cap=math.inf,None
    for i,speed in enumerate(current["w"][1:-1],1):
        temperature=max(1.,current["T"][i-1],current["T"][i])
        estimate=1.5e4*math.sqrt(temperature)
        threshold=max(6.e-4*estimate,6*w_floor*estimate)
        if speed<.8*new or old>=.02*estimate or speed<=threshold:
            continue
        baseline=max(previous["w"][i],.5*threshold)
        if speed>1.5*baseline:
            factor=min(1.,max(.35,.8/math.log(speed/baseline)))
            cap=min(cap,(current["dt"][0]*factor,i))
    return cap


def check(root,prefix,profiles,first,last):
    pinned_provenance(root,prefix/"prefix.sha256",range(first-1,last+1))
    solver={int(r["step"]):r for r in records(prefix/"solver.csv")}
    settings=tomllib.loads((root/"config.toml").read_text())
    cfg=settings["convection"]
    if not cfg["enabled"]:
        raise ValueError("Expected active convection")
    previous=state(root,first-1)
    source=records(profiles)
    for k in range(first,last+1):
        current=state(root,k)
        cap,face=wakeup(previous,current,cfg["w_floor"])
        r=solver[k]
        actual=current["dt_next"][0]
        # Allow the last bits of log and the following division to vary
        # between Python and Julia. Restrict to steps away from dt_min.
        if (r["mode"]!="trbdf2" or float(r["dt_s"])!=current["dt"][0] or
                actual<=settings["solver"]["dt_min"]):
            raise ValueError("Expected matched TR-BDF2 steps")
        if (actual>cap+2*math.ulp(actual) or
                (r["next_limiter"]=="convection" and abs(actual-cap)>2*math.ulp(actual))):
            raise ValueError(f"Wrong convection limit at step {k}")
        rows=[]
        for i,w in enumerate(current["w"][1:-1],1):
            v=next(source,None)
            if not v or (int(v["step"]),int(v["zone"]),float(v["w"]),float(v["T_K"]))!=(
                    k,i,w,current["T"][i-1]):
                raise ValueError("Wrong face or state")
            rows.append(v)
        peak=max(rows,key=lambda v:float(v["w"]))
        mach=max(float(v["w"])/float(v["cs_tdc_cm_s"]) for v in rows)
        yield dict(step=k,dt_s=r["dt_s"],next_limiter=r["next_limiter"],next_s=actual,
                   wakeup_s=cap if face else None,limiting_face=face,
                   peak_face=peak["zone"],peak_w=peak["w"],peak_mach_tdc=mach,
                   tau_at_peak=peak["tau_blob"],heat_flux_at_peak=peak["F_conv"])
        previous=current
    if next(source,None) is not None:
        raise ValueError("Extra convection rows")


if __name__=="__main__":
    if len(sys.argv)!=6:
        raise SystemExit(__doc__)
    data=list(check(*map(Path,sys.argv[1:4]),*map(int,sys.argv[4:])))
    writer=csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
