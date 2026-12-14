"""Evaluate the thermal and density caps of 5c940226 on pinned Eulerian steps.

Usage: cloud_step_limits.py RUN PREFIX FIRST LAST
The outgoing recommendation is conditional on the same accepted state.
Nothing here evolves a different trajectory or predicts its retry count.
"""
import csv
import math
from pathlib import Path
import re
import subprocess
import sys
import tomllib

from cloud_prefix import history, pinned_provenance


def state(root,k):
    keys = ("step","dt","dt_next","r","u","rho","T","w")
    args = ["h5dump","-y","-m","%.17g"]
    for i,key in enumerate(keys):
        args.extend(("-a","/meta/"+key) if i<3 else ("-d","/state/"+key))
    raw = subprocess.check_output([*args,root/"ck"/f"ck_{k:09d}.h5"],text=True)
    fields = re.findall(r'(?:ATTRIBUTE|DATASET) "(?:/state/)?(\w+)"',raw)
    if tuple(fields)!=keys:
        raise ValueError("Unexpected checkpoint fields")
    values = [list(map(float,v.split(","))) for v in re.findall(r"DATA \{(.*?)\}",raw,re.S)]
    data = dict(zip(keys,values,strict=True))
    n = len(data["T"])
    if (not n or not all(math.isfinite(x) for a in values for x in a)
            or len(data["rho"])!=n or any(len(data[key])!=n+1 for key in ("u","r","w"))
            or min(data["rho"]+data["T"])<=0 or data["step"]!=[k]):
        raise ValueError("Invalid state")
    return data


def limits(before,now):
    if before["r"]!=now["r"]:
        raise ValueError("Expected a fixed mesh")
    old = expanded = compression = (math.inf,None)
    for i,(rho,T) in enumerate(zip(now["rho"],now["T"],strict=True)):
        width = now["r"][i+1]-now["r"][i]
        T0 = before["T"][i]
        if width<=0:
            raise ValueError("Invalid shell")
        if rho<1e-12 or rho*width<20 or max(T,T0)<2800 or min(T,T0)>25000:
            continue
        dT = abs(math.log(T/T0))
        if dT>0.22:
            cap = (max(0.22/dT,0.25),i+1)
            expanded = min(expanded,cap)
            if rho>=1e-11 and rho*width>=100 and min(T,T0)<=11000:
                old = min(old,cap)
        if now["u"][i]>now["u"][i+1]:
            drho = abs(math.log(rho/before["rho"][i]))
            if drho>0.35:
                compression = min(compression,(max(0.35/drho,0.25),i+1))
    return old,expanded,compression


def audit(root,prefix,first,last):
    cfg = tomllib.loads((root/"config.toml").read_text())
    if cfg["mesh"]["mode"]!="eulerian" or not cfg["radiation"]["enabled"] or not 1<=first<=last:
        raise ValueError("Expected fixed-grid radiation steps")
    pinned_provenance(root,prefix/"prefix.sha256",range(first-1,last+1))
    _,rows = history(prefix/"solver.csv",((k,None) for k in range(1,last+1)))
    before = state(root,first-1)
    for k in range(first,last+1):
        now = state(root,k)
        row = rows[k-1]
        dt = float(row["dt_s"])
        if now["dt"]!=[dt] or dt<=0:
            raise ValueError("Wrong step size")
        old,temp,comp = limits(before,now)
        out = now["dt_next"][0]/dt
        eligible = row["mode"]=="trbdf2"
        proposed = min(out,temp[0],comp[0]) if eligible else out
        result = dict(step=k,dt_s=dt,mode=row["mode"],next_limiter=row["next_limiter"],
                      outgoing=out,capped=proposed,peak_w=max(map(abs,now["w"])),
                      peak_T=max(now["T"]))
        for key,(cap,shell) in zip(("original","temperature","density"),(old,temp,comp),strict=True):
            result[key] = cap if shell else None
            result[key+"_shell"] = shell
        yield result
        before = now


if __name__=="__main__":
    root,prefix,first,last = sys.argv[1:]
    data = list(audit(Path(root),Path(prefix),int(first),int(last)))
    writer = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
