"""Reconstruct LW exposure from Run 84 or a pinned cloud slice and both clocks."""
import csv
import math
from pathlib import Path
import sys

from check_native_cloud_lw import read, require
from cloud_prefix import clock_after, pinned_provenance, recorded_span
from compare_cloud_states import read as state, checkpoint_config
from lw_budget import band


def verify(root,sensitivity=None):
    if sensitivity is not None:
        pin = root/"pin"
        first,last = recorded_span(pin,1)
        pinned_provenance(root,pin/"prefix.sha256",range(first,last+1))
        yield from inspect_interval(root,root,pin,sensitivity,range(first+1,last+1))
        return
    steps = range(178,201)
    run = root/"hot200"
    parent = root/"z86-collapse"
    for path in (run,parent):
        pinned_provenance(path,root/"hot200.sha256",steps)
    yield from inspect_interval(run,parent,parent,root/"sensitivity",steps,86)


def inspect_interval(run,parent,ledger,sensitivity,steps,nz=None):
    costs = {int(r["step"]):r for r in read(ledger/"solver.csv")}
    responses = read(sensitivity/"response.csv")
    pairs = iter(read(sensitivity/"pairs.csv"))
    previous,start,old = state(parent/f"ck/ck_{steps.start-1:09d}.h5",precise=True)
    if nz is None:
        nz = len(old["T"])
    for n,response in zip(steps,responses,strict=True):
        header,clock,s = state(run/f"ck/ck_{n:09d}.h5",precise=True)
        cfg = checkpoint_config(header)
        group,c = band(cfg["radiation"]["edges_ev"])
        dt = float(response["dt"])
        require(group==3 and cfg["solver"]["newton_tol"]==1e-6 and int(response["step"])==n
                and dt>0 and len(s["T"])==nz and s["r"][0]==0 and s["r"]==old["r"],"Unexpected state")
        require(previous==header and clock_after(start,dt)==clock and dt==float(costs[n]["dt_s"])
                and clock==(float(costs[n]["time_s"]),float(costs[n]["time_lo_s"])),
                "Broken continuation")
        previous,start = header,clock
        rows = [{k:float(v) for k,v in next(pairs).items()} for _ in s["T"]]
        column = 0.
        for i in reversed(range(len(rows))):
            q = rows[i]
            T,E = s["T"][i],s["E_3"][i]
            require(all(math.isfinite(v) for v in q.values()) and
                    (q["step"],q["k"],q["dt"],q["T"],q["E"])==(n,i+1,dt,T,E)
                    and 10<=T<=1e4 and E>=0,"Wrong shell, energy or temperature range")
            nh = s["rho"][i]*(s["Y_nuc_1"][i]+2*s["Y_nuc_2"][i])/1.6735575e-24
            nh2 = .5*nh*s["x_chem_2"][i]
            column += nh2*(s["r"][i+1]-s["r"][i])
            x = column/5e14
            b = math.sqrt(1.380649e-16*T/1.6735575e-24)*1e-5
            f = .965/(1+x/b)**1.1+.035*math.exp(-8.5e-4*math.sqrt(1+x))/math.sqrt(1+x)
            exposure = c*E*dt
            expected = dict(nH_tot=nh,nH2=nh2,column=column,shield=f,unshielded=exposure,
                            direct=f*exposure,unshielded_forward=c*E*nh2,
                            lw=q["free"]*f,dx=q["implicit"]*s["x_chem_2"][i])
            for key,value in expected.items():
                # Independent arithmetic order, power and exponential libraries.
                require(math.isclose(q[key],value,rel_tol=32*sys.float_info.epsilon),
                        f"Step {n} shell {i+1} inconsistent {key}")
        peak = max(rows,key=lambda q:q["direct"])
        require(peak["direct"]==float(response["peak"]) and peak["k"]==int(response["k"])
                and all(math.isfinite(float(v)) for v in response.values()),"Bad response")
        for key in ("thermal","small_heat","momentum","small_force","pressure"):
            require(float(response[key])>=0,"Invalid sensitivity")
        yield dict(step=n,T_c=s["T"][0],rho_c=s["rho"][0],ratio=s["rho"][0]/s["rho"][1],
                   x_c=s["x_chem_2"][0],max_free=max(q["unshielded"] for q in rows),
                   max_direct=peak["direct"],max_implicit=max(abs(q["implicit"]) for q in rows),
                   max_dx=max(abs(q["dx"]) for q in rows),heat=response["thermal"],
                   small_heat=response["small_heat"],small_force=response["small_force"])
    require(next(pairs,None) is None,"Unexpected shells")


if __name__=="__main__":
    data = list(verify(*map(Path,sys.argv[1:])))
    out = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    out.writeheader()
    out.writerows(data)
