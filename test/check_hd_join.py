"""Compare the original Run 95 decision and a local continuity experiment."""
import csv
from pathlib import Path
import re
import subprocess
import sys

from check_native_cloud_lw import read, require
from cloud_prefix import clock_after, pinned_provenance
from compare_cloud_states import read as state


def proposed(path):
    value=subprocess.check_output(["h5dump","-a","/meta/dt_next","-y","-m","%.17g",path],text=True)
    dt,=re.findall(r"DATA\s*\{\s*([^\s}]+)\s*\}",value)
    return float(dt)


def report(root):
    original,joined = root/"jump",root/"joined"
    limit = root/"limit"
    pinned_provenance(original,original/"pin/prefix.sha256",range(439,451))
    pinned_provenance(limit,limit/"pin/prefix.sha256",range(449,452))
    for n in (449,450):
        name = f"ck/ck_{n:09d}.h5"
        subprocess.run(["h5diff","-q",original/name,limit/name],check=True)
    first = "ck/ck_000000449.h5"
    subprocess.run(["h5diff","-q",original/first,joined/first],check=True)
    cfg,t,start = state(original/first,precise=True)
    require(max(start["T"])<=2000., "A shell already uses the high branch")
    rates = read(original/"pin/solver.csv")
    require([int(r["step"]) for r in rates]==list(range(440,451)), "Missing steps")
    same,following=read(limit/"pin/solver.csv")
    require(same==rates[-1] and following["step"]=="451","Different run or cost")
    altered, = read(joined/"solver.csv")
    for trial,source,event in (("original",original,rates[-1]), ("joined",joined,altered),
                               ("following",limit,following)):
        step=int(event["step"])
        if trial=="following":
            cfg,t,start=state(limit/"ck/ck_000000450.h5",precise=True)
        code,end,s = state(source/f"ck/ck_{step:09d}.h5",precise=True)
        dt=float(event["dt_s"])
        proposal=proposed(source/f"ck/ck_{step-1:09d}.h5")
        require(dt>0 and event["mode"]=="trbdf2" and event["rejected_error"]=="0" and
                dt*2**int(event["rejected_newton"])==proposal,"Different starting proposal")
        require(step==(451 if trial=="following" else 450) and cfg==code and start["r"]==s["r"] and
                clock_after(t,dt)==end==(float(event["time_s"]),float(event["time_lo_s"])),
                "Wrong mesh, clock or configuration")
        ledger=source if trial=="joined" else source/"pin"
        stages=[r for r in read(ledger/"h2_stages.csv") if r["step"]==event["step"]]
        require([r["stage"] for r in stages]==["midpoint","endpoint"] and
                sum(int(r["newton"]) for r in stages)==int(event["newton"]),"Stage mismatch")
        discarded=int(event["gmres"])-sum(int(r["gmres"]) for r in stages)
        require(discarded>=0,"Negative discarded cost")
        yield dict(trial=trial,step=step,discarded=discarded,proposal=proposal,dt_s=dt,
                   T_start=start["T"][0],T_end=s["T"][0],
                   shells_above=sum(T>2000. for T in s["T"]),
                   xH2=s["x_chem_2"][0],xHD=s["x_chem_6"][0],
                   **{k:event[k] for k in ("mode","gmres","newton","rejected_newton",
                                           "rejected_error","error_estimate","h2_transfers")})


if __name__=="__main__":
    rows=list(report(Path(sys.argv[1])))
    writer=csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
