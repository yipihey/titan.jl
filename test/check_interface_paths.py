"""Reconcile coupled spatial replays of the two-sided IR interface scheme."""
from decimal import Decimal, localcontext
from itertools import product
from math import fsum
from pathlib import Path
import sys

from check_chord_trial import equal, history, inspect, ray_layout, weights
from check_precision_defect import A_RAD, C, checkpoint, peaks, read, records, report, save
from cloud_ledger_balance import rows
from cloud_spectrum import check
from compare_cloud_states import compare

PARTS = (1,2,4)
LEVELS = (1,8,32)


def initial_layout(source,folder,bins,grid):
    spans = list(ray_layout(len(grid),30,34,bins))
    bath = Decimal(A_RAD*54.5**4)
    if bins>1:
        layout, = records(folder/"layout.csv")
        check((int(layout["first"]),int(layout["last"]),int(layout["bins"]),layout["shape"])
              ==(30,34,bins,"profile") and int(layout["segments"])==spans[-1].stop
              and Decimal(float(layout["bath"]))==bath,"Changed path layout")
        start = folder/"initial.h5"
        for key in ("/meta","/controller"):
            equal(source,start,key,key)
        check(not any(x["changed"] for x in compare(source,start)),"Changed initial matter")
    else:
        start = source
    info = inspect(start,grid,spans,bath,history(source,len(grid)))
    check((info["max_range"]==0)==(bins==1),"Unexpected subdivision profile")
    return spans,bath,dict(bins=bins,steps=0,seq=0,**info)


def metrics(folder,bins,p,flux):
    path = folder/str(p)
    steps = list(records(path/"sequence.csv"))
    costs = list(records(path/"cost.csv"))
    check([int(s["goal"]) for s in steps]==list(range(1,p+1)) and
          [s["step"] for s in costs]==[s["step"] for s in steps],"Changed step sequence")
    return dict(bins=bins,steps=p,mean33=flux[0][32],last33=flux[1][32],
                newton=sum(int(s["accepted_newton"]) for s in steps),
                gmres=sum(int(s["gmres"]) for s in steps),
                net_s=fsum(float(c["wall_s"])-float(c["compile_s"]) for c in costs),
                allocated=sum(int(c["bytes"]) for c in costs),
                peak_rss=max(int(c["peak_rss_bytes"]) for c in costs),
                absolute_erg=fsum(abs(float(s["imbalance"])) for s in steps))


def spatial(root,parent,trials,out):
    source = checkpoint(root,1396)
    cfg,_,s = read(source,precise=True)
    grid = weights(s["r"])
    check(len(grid)==101,"Wrong grid")
    out.mkdir()
    flux,paths = {},{}
    angular,work,changes,fields = [],[],[],[]
    for bins in LEVELS:
        folder = parent if bins==1 else trials/str(bins)
        spans,bath,initial = initial_layout(source,folder,bins,grid)
        angular.append(initial)
        paths[bins],flux[bins] = report(root,folder,out/str(bins),1396,PARTS,
                                       span=1,compare_profiles=compare)
        for p in PARTS:
            for i in range(1,p+1):
                path = folder/str(p)/f"trial-{1396+i}.h5"
                angular.append(dict(bins=bins,steps=p,seq=i,**inspect(path,grid,spans,bath)))
            work.append(metrics(folder,bins,p,flux[bins][p]))
    for p in PARTS:
        by_level = {b:flux[b][p] for b in LEVELS}
        for a,b in ((1,8),(8,32),(1,32)):
            changes.extend(dict(steps=p,**v) for v in peaks(cfg,s,by_level,(a,b),interior=False))
            fields.extend(dict(steps=p,left=a,right=b,**v)
                          for v in compare(paths[a][str(p)],paths[b][str(p)]))
    save(out/"spatial.csv",changes)
    save(out/"fields.csv",fields)
    save(out/"angular.csv",angular)
    save(out/"work.csv",work)


def operator(root,trials,out):
    _,_,s = read(checkpoint(root,1396),precise=True)
    probes = list(rows(trials/"operator.csv"))
    columns = list(rows(trials/"columns.csv"))
    durations = [c["dt"] for c in columns]
    check(len(set(durations))==len(columns)==3 and durations[-1]==(s["r"][32]-s["r"][31])/C,
          "Missing sweep lengths")
    check([(p["dt"],p["bins"]) for p in probes]==list(product(durations,LEVELS)),
          "Incomplete operator probes")
    for p in probes:
        for name in ("flux","pressure"):
            check(p[name+"_error"]==abs((p["ad_"+name]-p["fd_"+name])/p["ad_"+name]),
                  "Derivative comparison mismatch")
        check(p["low"]>0 and 0<=p["balance"] and 0<=p["err"],"Invalid path")
    for c in columns:
        check(c["active"]==33 and c["worst"]>=0,"Incomplete flux response")
    save(out/"operator.csv",probes)
    save(out/"columns.csv",columns)


if __name__=="__main__":
    check(__debug__,"Run with Python assertions enabled")
    root,parent,trials,out = map(Path,sys.argv[1:])
    with localcontext() as ctx:
        ctx.prec = 90
        spatial(root,parent,trials,out)
        operator(root,trials,out)
