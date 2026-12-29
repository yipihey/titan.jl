"""Separate sampling offsets from differences in pulse height."""
import csv
import math
from pathlib import Path
import sys

sys.path.insert(0,"docs/verification/graded-transfer/options/cloud209/branch/front/streaming/pulse")
from compare import at
from graded_crossing import write


def fall(rows,level):
    peak=max(range(len(rows)),key=lambda i:rows[i]["L126"])
    for a,b in zip(rows[peak:],rows[peak+1:]):
        if a["L126"] >= level > b["L126"]:
            dt=b["seconds"]-a["seconds"]
            return a["seconds"] + dt*(level-a["L126"])/(b["L126"]-a["L126"]),dt
    raise ValueError("Missing falling crossing")


def phase(folder,ref,screen):
    with (folder/"curves.csv").open() as f:
        rows=list(csv.DictReader(f))
    x,y=[[dict(seconds=float(r["seconds"]),L126=float(r["L126"])) for r in rows if r["label"]==k]
         for k in ("reference","screen")]
    t=max((r["seconds"] for r in x+y),key=lambda s:abs(at(x,s,"L126")-at(y,s,"L126")))
    print(t,at(x,t,"L126"),at(y,t,"L126"))
    data=[]
    for fraction in (.9,.75,.5,.25,.1):
        level=fraction*max(r["L126"] for r in x)
        a,ha=fall(x,level)
        b,hb=fall(y,level)
        data.append(dict(fraction=fraction,level_Lsun=level,reference_s=a,screen_s=b,
                         offset_s=b-a,reference_dt_s=ha,screen_dt_s=hb))
    write(folder/"fall.csv",data)
    stages=[]
    with (folder/"solver.csv").open() as f:
        solver={(r["label"],int(r["step"])):r for r in csv.DictReader(f)}
    for label,root in (("reference",ref),("screen",screen)):
        with (root/"h2_stages.csv").open() as f:
            pair=[r for r in csv.DictReader(f) if r["step"]=="6163"]
        mid,end=pair
        assert (mid["stage"],end["stage"])==("midpoint","endpoint")
        prev,now,after=[solver[label,k] for k in (6162,6163,6164)]
        raw=.9*float(now["error_estimate"])**(-.55)*float(prev["error_estimate"])**.20
        actual=float(after["dt_s"])/float(now["dt_s"])
        # Test the iteration threshold against the observed growth.
        n=max(int(mid["newton"]),int(end["newton"]))
        assert n in (6,7) and math.isclose(actual,min(raw,1.2 if n==7 else 1.5),rel_tol=1e-14)
        stages.append(dict(label=label,mid_newton=mid["newton"],end_newton=end["newton"],
                           mid_solves=mid["solves"],unlimited_factor=raw,actual_factor=actual))
    write(folder/"growth.csv",stages)


if __name__=="__main__":
    phase(*map(Path,sys.argv[1:]))
