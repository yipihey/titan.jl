"""Replay Run 104's measured optical history through an exterior annulus."""
from itertools import groupby
from math import fsum, isfinite, pi
from pathlib import Path
import sys

from check_hot_background import C
from cloud_common_time import history, clock, time
from cloud_ledger_balance import consistent
from cloud_prefix import pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, shell_volume
from compare_projection_window import save
from optical_transport import Linear, Shell, implicit, retarded
from verification_csv import records

SUN = 3.828e33
DAY = 86400.
INNER, OUTER = 46,65
TERMS = ("continuum","line","work","motion")


def checked_faces(source,medium,inner,outer):
    """Match signed endpoint fluxes and check the static radiation balance."""
    states,_ = history(source/"pin")
    steps = [int(float(r["step"])) for r in states]
    pinned_provenance(source,source/"pin/prefix.sha256",steps)
    faces = iter(records(medium/"faces.csv"))
    budget = iter(records(medium/"budget.csv"))
    t0 = time(states[0])
    for step,entry in zip(steps,states,strict=True):
        _,stamp,q = read(checkpoint(source,step),precise=True)
        check(stamp==clock(entry),"Clock mismatch")
        for k in range(inner,outer+1):
            f = {key:float(x) for key,x in next(faces).items()}
            check((step,k,q["r"][k],q["E_2"][k-1],q["F_2"][k])==
                  (f["step"],f["k"],f["r"],f["E"],f["stored"]),"Changed optical sample")
            check(all(map(isfinite,f.values())) and 0<=f["tie"]<=1,"Invalid face data")
            power = 4*pi*f["r"]**2*f["stored"]
            row=None
            if k>inner:
                row = {key:float(x) for key,x in next(budget).items()}
                check((row["step"],row["k"])==(step,k) and all(map(isfinite,row.values())),
                      "Invalid source sample")
                rates = {key:row[key] for key in TERMS}
                # The state is also the old state in this snapshot. Its
                # residual is net outward power minus local production.
                # Allow a rounding per product, sum and division in the
                # two independently assembled spherical face terms.
                consistent(fsum((power,-prev,-row["residual"],-fsum(rates.values()))),0.,
                           abs(power)+abs(prev)+fsum(map(abs,rates.values())),16)
            yield step,time(entry)-t0,k,q,f,power,row
            prev = power
    check(next(faces,None) is None and next(budget,None) is None,"Unpaired rows")


def extract(source,medium):
    for step,t,k,_,f,power,row in checked_faces(source,medium,INNER,OUTER):
        check(f["tie"]==1 and 0<f["h"]<=1 and f["target"]==C*(f["h"]*f["E"])>0,
              "Expected a streaming face")
        check(f["stored"]>0,"Expected outward optical flux")
        rates = {key:row[key] for key in TERMS} if row else dict.fromkeys(TERMS,0.)
        yield dict(step=step,t=float(t),k=k,r=f["r"],h=f["h"],
                   luminosity=power,E=f["E"],flux_gap=f["stored"]/f["target"]-1,**rates)


def medium(rows,*,stride=1,vacuum=False):
    t = [block[0]["t"] for block in rows]
    take = sorted(set(range(0,len(rows),stride))|{len(rows)-1})
    def interp(y):
        return Linear([t[i] for i in take],[y[i] for i in take])
    incoming = interp([block[0]["luminosity"] for block in rows])
    shells = []
    for k in range(1,OUTER-INNER+1):
        a,b = rows[0][k-1]["r"],rows[0][k]["r"]
        speed = interp([C if vacuum else C*block[k]["h"] for block in rows])
        source = interp([0. if vacuum else fsum(block[k][key] for key in TERMS) for block in rows])
        shells.append(Shell(a,b,speed,source,rows[0][k]["E"]*shell_volume(a,b)))
    return incoming,shells


def snapshots(samples):
    blocks = []
    for step,group in groupby(records(samples),lambda r:int(r["step"])):
        rows = [{k:float(v) for k,v in r.items()} for r in group]
        check([r["k"] for r in rows]==list(range(INNER,OUTER+1)) and
              len({r["t"] for r in rows})==1 and all(isfinite(v) for r in rows for v in r.values()),
              "Incomplete optical samples")
        check(step==1862+len(blocks) and (not blocks or
              all(a["r"]==b["r"] for a,b in zip(blocks[0],rows))),"Changing snapshot order or radii")
        blocks.append(rows)
    check(len(blocks)>19 and blocks[0][0]["t"]==0.,"Missing comparison interval")
    return blocks


def signals(samples):
    blocks = snapshots(samples)
    full = medium(blocks)
    coarse = medium(blocks,stride=2)
    vacuum = medium(blocks,vacuum=True)
    incoming,shells = full
    trials = dict(donor={},half=dict(parts=2),fine=dict(parts=16),radial=dict(parts=16,radial=True),
                  split4=dict(parts=16,split=4),split16=dict(parts=16,split=16),
                  refined=dict(parts=32,split=16))
    calculated = {name:list(implicit(*full,**opts)) for name,opts in trials.items()}
    for i,block in enumerate(blocks):
        step,t = int(block[0]["step"]),block[0]["t"]
        # Restrict to complete paths from the measured incident history.
        if step<1880:
            continue
        for j,cell in enumerate(shells,1):
            origin,flux,energy = retarded(incoming,shells[:j],t)
            check(t-origin >= (cell.outer-shells[0].inner)/C,"Early retarded signal")
            sparse = retarded(coarse[0],coarse[1][:j],t)[1]
            free = retarded(vacuum[0],vacuum[1][:j],t)[1]
            yield dict(step=step,face=INNER+j,days=t/DAY,delay_days=(t-origin)/DAY,
                       emitted=incoming(origin)/SUN,native=block[j]["luminosity"]/SUN,
                       retarded=flux/SUN,sparse=sparse/SUN,vacuum=free/SUN,
                       cumulative_erg=energy,**{k:x[i][j-1]/SUN for k,x in calculated.items()})


def crossing(rows,key,level):
    for a,b in zip(rows,rows[1:]):
        if a[key]<level<=b[key]:
            return a["days"]+(b["days"]-a["days"])*(level-a[key])/(b[key]-a[key])
    return None


def compare(rows,out):
    summary,arrival,budget = [],[],[]
    for k in range(INNER+1,OUTER+1):
        data = [r for r in rows if r["face"]==k]
        def gap(left,right):
            return max(abs(r[left]-r[right]) for r in data)
        def integral(name):
            return fsum((b["days"]-a["days"])*(a[name]+b[name])/2
                        for a,b in zip(data,data[1:]))*SUN*DAY
        exact = data[-1]["cumulative_erg"]-data[0]["cumulative_erg"]
        budget.append(dict(face=k,exact_erg=exact,**{name+"_erg":integral(name) for name in
                           ("retarded","native","donor","fine","radial","split4","split16")}))
        summary.append(dict(face=k,refined_time=gap("split16","refined"),
                            replay=gap("donor","native"),time=gap("donor","fine"),
                            half_time=gap("half","fine"),sampling=gap("sparse","retarded"),
                            medium=gap("vacuum","retarded"),
                            **{name:gap(name,"retarded") for name in
                               ("native","fine","radial","split4","split16")}))
        for level in (6,8,10):
            arrival.append(dict(face=k,level=level,**{key:crossing(data,key,level) for key in
                                ("native","donor","fine","radial","split4","split16",
                                 "retarded","sparse","vacuum")}))
    out.mkdir()
    save(out/"summary.csv",summary)
    save(out/"arrival.csv",arrival)
    save(out/"energy.csv",budget)
    save(out/"light.csv",(r for r in rows if r["face"] in (58,62,65)))


if __name__=="__main__":
    samples,out = map(Path,sys.argv[1:3])
    if len(sys.argv)>3:
        save(samples,extract(*map(Path,sys.argv[3:])))
    compare(list(signals(samples)),out)
