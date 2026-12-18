"""Audit native and extended band solves on the identical IR operator."""
from decimal import localcontext
from pathlib import Path
import sys

from check_interface_paths import PARTS, metrics, initial_layout, inspect, weights
from check_precision_defect import checkpoint, peaks, read, records, report, save
from check_thermal_grid import profiles
from check_precision_storage import samples, storage_stats
from cloud_ledger_balance import rows
from cloud_spectrum import check


def factor_builds(factor,n):
    builds = list(rows(factor/"factors.csv"))
    check(builds and all(v["columns"]==n+v["active"] and
                         2<=v["first"]<=v["last"]<=n and
                         0<v["active"]<=v["last"]-v["first"]+1 and v["nonzero"]>0 and
                         v["theta"] in (.5,1.) for v in builds),"Missing combined solve")
    return builds


def audit(root,parent,factor,out):
    source = checkpoint(root,1396)
    cfg,_,s = read(source,precise=True)
    grid = weights(s["r"])
    spans,bath,_ = initial_layout(source,parent,1,grid)
    out.mkdir()
    paths,flux = {},{}
    work,fields,changes,energies,storage = [],[],[],[],[]
    for name,folder in (("lw",parent),("both",factor)):
        paths[name],flux[name] = report(root,folder,out/name,1396,PARTS,span=1)
        for p in PARTS:
            info = metrics(folder,1,p,flux[name][p])
            work.append(dict(method=name,**info))
            probes = factor.parent/"wide"/name
            steps = list(samples(root,folder/str(p),probes,records(folder/str(p)/"sequence.csv"),start=1396))
            storage.append(dict(method=name,steps=p,**storage_stats(steps)))
            for i in range(1,p+1):
                path = folder/str(p)/f"trial-{1396+i}.h5"
                energies.append(dict(method=name,steps=p,seq=i,**inspect(path,grid,spans,bath)))
    for p in PARTS:
        a,b = (paths[label][str(p)] for label in ("lw","both"))
        fields.extend(dict(steps=p,**v) for v in profiles(a,b))
        series = {k:v[p] for k,v in flux.items()}
        changes.extend(dict(steps=p,**v) for v in peaks(cfg,s,series,("lw","both"),interior=False))
    builds = factor_builds(factor,len(grid))
    save(out/"work.csv",work)
    save(out/"fields.csv",fields)
    save(out/"flux.csv",changes)
    save(out/"energy.csv",energies)
    save(out/"storage.csv",storage)
    save(out/"builds.csv",builds)


if __name__=="__main__":
    check(__debug__,"Run with Python assertions enabled")
    with localcontext() as ctx:
        ctx.prec = 90
        audit(*map(Path,sys.argv[1:]))
