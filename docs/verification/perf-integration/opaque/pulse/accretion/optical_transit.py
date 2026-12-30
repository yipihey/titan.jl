"""Drive the seven-shell optical vacuum benchmark with late accretion light curves."""
import csv
from math import fsum, isfinite
from pathlib import Path
import sys

from cloud_prefix import file_digest
from cadence import decompose
from vacuum import C, LSUN, at, drive, ledger, read, subdivide


def fall(rows,key,level):
    crossings = [(a,b) for a,b in zip(rows,rows[1:]) if a[key]>level>=b[key]]
    if len(crossings)!=1:
        raise ValueError(f"need one downward {key} crossing at {level}")
    a,b = crossings[0]
    t,u = a["seconds"],b["seconds"]
    return t,t+(u-t)*(a[key]-level)/(a[key]-b[key]),u


def area(rows,left,right):
    # Integrate the absolute difference of two linear interpolants exactly.
    def segment(a,b):
        x,y = a[left]-a[right],b[left]-b[right]
        width = b["seconds"]-a["seconds"]
        if x*y<0:
            return width*(x*x+y*y)/(2*(abs(x)+abs(y)))
        return width*(abs(x)+abs(y))/2
    return fsum(segment(a,b) for a,b in zip(rows,rows[1:]))


def replay(grid,state,rows,sub):
    # Refine the time integration without adding information at the inlet.
    subrows = [rows[0]]
    for a,b in zip(rows,rows[1:]):
        for j in range(1,sub):
            subrows.append(dict(step=None,L169=None,**{
                k:a[k]+(b[k]-a[k])*j/sub for k in ("seconds","L162")}))
        subrows.append(b)
    return [r for r in drive(grid,state,subrows) if r["step"] is not None]


def split(grid,state,n):
    # Preserve energy in each original shell. A radial beam at constant
    # luminosity has equal stored energy per unit length.
    fine = subdivide(grid,n)
    energy = [(b**3-a**3)*e/n for a,b,e in zip(grid[:-1],grid[1:],state,strict=True)]
    density = [energy[i//n]/(b**3-a**3) for i,(a,b) in enumerate(zip(fine,fine[1:]))]
    return fine,density


def report(grid,state,rows,refine=False):
    if (rows[0]["seconds"]!=0 or any(a["seconds"]>=b["seconds"] for a,b in zip(rows,rows[1:]))
            or not all(isfinite(r[k]) for r in rows for k in ("seconds","L162","L169"))):
        raise ValueError("invalid optical history")
    travel = (grid[-1]-grid[0])/C
    outputs = replay(grid,state,rows,1)
    for sub in (4,16):
        for r,x in zip(outputs,replay(grid,state,rows,sub),strict=True):
            if r["seconds"]!=x["seconds"]:
                raise ValueError("clock mismatch")
            r[f"outer{sub}"] = x["outer"]
    models = ["observed","outer","outer4","outer16","mean","delayed"]
    if refine:
        for n in (4,16):
            fine = replay(*split(grid,state,n),rows,16)
            for key in ("outer","mean"):
                name = f"{key}_split{n}"
                models.append(name)
                for r,x in zip(outputs,fine,strict=True):
                    if r["seconds"]!=x["seconds"]:
                        raise ValueError("grid clock mismatch")
                    r[name] = x[key]
    for r in outputs:
        r["zero"] = 0.
    norm = area(outputs,"observed","zero")
    for level in (150,200,250):
        lo,t,hi = fall(rows,"L162",level)
        for key in models:
            a,b,c = fall(outputs,key,level)
            yield dict(level=level,model=key,light_s=travel,lower_s=a-hi,
                       lag_s=b-t,upper_s=c-lo,
                       peak_diff_Lsun=max(abs(r[key]-r["observed"]) for r in outputs),
                       abs_area_fraction=area(outputs,key,"observed")/norm)


def energy(control,trial):
    for d in decompose(control,trial,("L125","L162","L166","L169")):
        key = d["field"]
        times = sorted({r["seconds"] for r in control+trial})
        samples = [dict(seconds=t,a=at(control,t,key),b=at(trial,t,key),zero=0.) for t in times]
        if any(min(r["a"],r["b"])<0 for r in samples):
            raise ValueError("expected outward optical luminosity")
        amount = area(samples,"a","zero")
        yield dict(**d,control_erg=amount*LSUN,trial_erg=area(samples,"b","zero")*LSUN,
                   unsigned_fraction=area(samples,"a","b")/amount)


def trajectories(parent):
    ck = parent/"ck/ck_000005200.h5"
    _,_,s = read(ck,precise=True,include_h2=False)
    curves = ledger(Path(__file__).with_name("curves.csv"))
    for label in ("opaque","loose","rtol02"):
        path = [r for r in curves if r["label"]==label]
        if path[0]["sha256"]!=file_digest(ck):
            raise ValueError("wrong initial state")
        rows = [{k:float(r[k]) for k in ("step","seconds","L125","L162","L166","L169")} for r in path]
        if any(r["step"]!=5200+i for i,r in enumerate(rows)):
            raise ValueError("missing steps")
        if label=="opaque":
            control = rows
        if rows[0]["seconds"]!=0 or rows[-1]["seconds"]!=control[-1]["seconds"]:
            raise ValueError("clock mismatch")
        yield label,s,rows,control


def run(parent,mode):
    for label,s,rows,control in trajectories(parent):
        if mode=="energy":
            if label!="opaque":
                for record in energy(control,rows):
                    yield dict(label=label,**record)
            continue
        if mode!="transit":
            raise ValueError("expected energy or transit")
        for record in report(s["r"][162:170],s["E_2"][162:169],rows,refine=label=="opaque"):
            yield dict(label=label,**record)


if __name__=="__main__":
    records = list(run(Path(sys.argv[1]),sys.argv[2]))
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
