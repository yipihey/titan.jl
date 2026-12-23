"""Compare a source-loaded branch with a package-image replay, including low words."""
from math import fsum,isfinite
from pathlib import Path
import re
import subprocess
import sys
from cloud_prefix import file_digest
from graded_timestep import read
from graded_crossing import write


def fields(path):
    names = ("rho","rho_lo","E","E_lo","F")
    args = [v for name in names for v in ("-d","/state/"+name)]
    text = subprocess.check_output(["h5dump","-m","%.17g","-y",*args,path],text=True)
    blocks = re.findall(r"DATA \{\n(.*?)\n\s*\}",text,re.S)
    result = {}
    for key,block,n in zip(names,blocks,(101,101,606,606,612),strict=True):
        x = list(map(float,block.split(",")))
        if len(x)!=n or not all(map(isfinite,x)):
            raise ValueError("Invalid branch field "+key)
        result[key] = x
    return result


def compare(a,b,key,group):
    stride = 1 if key=="rho" else 6
    peak = diff = relative = 0.
    for i in range(group-1,len(a[key]),stride):
        x,y = a[key][i],b[key][i]
        u,v = (0.,0.) if key=="F" else (a[key+"_lo"][i],b[key+"_lo"][i])
        delta = abs(fsum((x,-y,u,-v)))
        scale = max(abs(x+u),abs(y+v))
        peak,diff = max(peak,scale),max(diff,delta)
        if scale:
            relative = max(relative,delta/scale)
        elif delta:
            raise ValueError("Unscaled difference")
    return dict(key=key,group=group,peak=peak,diff=diff,normalized=diff/peak if peak else 0.,
                local_max=relative)


def measure(root,out):
    for r in read(out/"steps.csv"):
        if r["label"]!="trial":
            continue
        step = int(r["step"])
        path = root/"ck"/f"ck_{step:09d}.h5"
        trial = out/f"trial-{step}.h5"
        if file_digest(path)!=r["sha"]:
            raise ValueError("Changed branch checkpoint")
        a,b = fields(path),fields(trial)
        for key in ("rho","E","F"):
            for group in range(1,2 if key=="rho" else 7):
                yield dict(step=step,**compare(a,b,key,group))


if __name__=="__main__":
    root,out,dest = map(Path,sys.argv[1:])
    write(dest,list(measure(root,out)))
