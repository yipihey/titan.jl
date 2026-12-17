"""Independent Run 88 tests at fixed duration and with the recorded proposal."""
import csv
import re
from pathlib import Path
import subprocess
import sys
import tomllib

from check_native_cloud_lw import read, require
from cloud_prefix import pinned_provenance
from compare_cloud_states import checkpoint_config, differences, read as checkpoint
from lw_budget import band


def rows(folder,name,n):
    return [r for r in read(folder/(name+".csv")) if int(r["step"])==n]


def proposed(path):
    raw = subprocess.check_output(["h5dump","-a","/meta/dt_next","-m","%.17g",path],text=True)
    value, = re.findall(r"\(0\):\s*(\S+)",raw)
    return float(value)


def measure(folder,n,cfg):
    event, = rows(folder,"solver",n)
    budget, = rows(folder,"conservation",n)
    stages = rows(folder,"h2_stages",n)
    require([s["stage"] for s in stages]==["midpoint","endpoint"],"Missing TR-BDF2 stage")
    gmres = sum(int(s["gmres"]) for s in stages)
    require(sum(int(s["newton"]) for s in stages)==int(event["newton"]),
            "Accepted Newton count differs from stage records")
    retries = int(event["rejected_newton"])+int(event["rejected_error"])
    total = int(event["gmres"])
    require(total>=gmres and (retries or total==gmres),"Unaccounted GMRES iterations")
    coupling = max(float(s[k]) for s in stages for k in ("relative","thermal"))
    require(coupling<=cfg["solver"]["h2_coupling_tol"],"Failed H₂ coupling check")
    header,clock,state = checkpoint(folder/f"ck/ck_{n:09d}.h5",precise=True)
    require(checkpoint_config(header)==cfg,"Unexpected endpoint configuration")
    require(clock==(float(event["time_s"]),float(event["time_lo_s"])),"Clock mismatch")
    group,factor = band(cfg["radiation"]["edges_ev"])
    require(group==3 and min(state["E_3"])>=0,"Invalid LW energy")
    dt = float(event["dt_s"])
    return clock,state,dict(step=n,dt_s=dt,retries=retries,gmres=total,accepted=gmres,
        newton=int(event["newton"]),wall_s=event["wall_s"],error=event["error_estimate"],
        transfers=event["h2_transfers"],coupling=coupling,
        imbalance=abs(float(budget["imbalance"])/float(budget["flux_work"])),
        lw_exposure=factor*max(state["E_3"])*dt)


def check(source,run):
    require(pinned_provenance(source,source.with_suffix(".sha256"),[149,150,151])==
            "dd749cfb6070abaecae745dc86190fc7ee9351967089ad27c6276670021f7e60","Wrong run")
    cfg = tomllib.loads((source/"config.toml").read_text())
    require("precond_lw" not in cfg["solver"],"Unexpected baseline")
    trial = dict(cfg,solver=dict(cfg["solver"],precond_lw=True))
    cases = [(150,"1-150","4-free-150"),(151,"2-151","3-free-151")]
    for n,fixed,free in cases:
        clock,ref,control = measure(source,n,cfg)
        for name in ("original",fixed,free):
            if name=="original":
                end,state,record = clock,ref,control
            else:
                folder = run/name
                require(tomllib.loads((folder/"config.toml").read_text())==trial,
                        "Unexpected solver configuration")
                require((folder/"boundary.toml").read_bytes()==(source/"boundary.toml").read_bytes(),
                        "Changed boundary conditions")
                start = f"ck/ck_{n-1:09d}.h5"
                for group in ("/state","/meta"):
                    subprocess.run(["h5diff","-q",source/start,folder/start,group,group],check=True)
                end,state,record = measure(folder,n,trial)
                require(state["r"]==ref["r"],"Different mesh")
                if name==fixed:
                    require(end==clock and record["dt_s"]==control["dt_s"],"Different duration")
                else:
                    require(record["dt_s"]==proposed(source/start) and record["retries"]==0,
                            "Full proposal was not accepted")
                    if n==150:
                        path = f"ck/ck_{n:09d}.h5"
                        subprocess.run(["h5diff","-q",run/fixed/path,folder/path],check=True)
            # A free proposal may finish later. In that case no pointwise
            # difference relative to the original endpoint is meaningful.
            gaps = dict(T_K=None,rho_rel=None,x_H2=None,lw_rel=None)
            if end==clock:
                for key,field,metric in (("T_K","T","max_abs"),("rho_rel","rho","max_fractional"),
                                         ("x_H2","x_chem_2","max_abs"),("lw_rel","E_3","relative_sup")):
                    gaps[key] = differences(clock[0],field,ref[field],state[field])[metric]
            yield dict(sample=name,**record,**gaps)


if __name__=="__main__":
    records = list(check(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
