"""Partition the actual pressure impulse using the archived EOS and both stages."""
import csv
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[4]/"test"))
from check_radiation_trace import rows, save

KB = 1.380649e-16
PC = 3.0856775814913673e18
YEAR = 31557600


def fields(path):
    data = {}
    with path.open() as f:
        for row in csv.DictReader(f):
            key = (int(row.pop("step")),row.pop("point"))
            z = {k:float(v) for k,v in row.items()}
            cells = data.setdefault(key,[])
            assert all(map(math.isfinite,z.values())) and z["shell"]==len(cells)+1
            assert min(z[k] for k in ("rho","T","dm_g","pg","n","r_cm"))>0
            cells.append(z)
    grid = [z["r_cm"] for z in data[0,"accepted"]]
    assert len(grid)==200 and len(data)==47 and all(a<b for a,b in zip(grid,grid[1:]))
    for cells in data.values():
        assert [z["r_cm"] for z in cells]==grid
    return data


def drop(a,b):
    # Positive means outward. First separate gas particle count per gram
    # from rho*T. Use the exact midpoint product rule in both differences.
    q1,q2 = a["n"]/a["rho"],b["n"]/b["rho"]
    rt1,rt2 = a["rho"]*a["T"],b["rho"]*b["T"]
    def extra(z):
        return z["pg"]-KB*z["T"]*z["n"]
    return dict(density=KB*(q1+q2)*(a["T"]+b["T"])*(a["rho"]-b["rho"])/4,
                temperature=KB*(q1+q2)*(a["rho"]+b["rho"])*(a["T"]-b["T"])/4,
                particles=KB*(rt1+rt2)*(q1-q2)/2,
                remainder=extra(a)-extra(b),turbulent=a["pt"]-b["pt"])


def force(pair):
    a,b = pair
    area = 4*math.pi*a["r_cm"]*a["r_cm"]
    return {k:area*v for k,v in drop(a,b).items()}


def dual(pair):
    return (pair[0]["dm_g"]+pair[1]["dm_g"])/2


def trace(data):
    for step in range(42):
        for k in (119,130,131,132):
            a,b = data[step,"accepted"][k-1:k+1]
            terms = {name:x/dual((a,b)) for name,x in force((a,b)).items()}
            yield dict(step=step,face=k,time_yr=a["time_s"]/YEAR,r_pc=a["r_cm"]/PC,
                       speed_cm_s=a["u_cm_s"],dlnrho=math.log(a["rho"]/b["rho"]),
                       dlnT=math.log(a["T"]/b["T"]),**terms)


def impulse(data,stages):
    reference = rows(HERE.parents[2]/"z19-density/eddy-exchange/red-pressure.csv")
    for ref,step in zip(reference,range(37,42),strict=True):
        k = int(ref["face"])
        assert k==119 and step==int(ref["step"])
        n,g,b = [data[key][k-1:k+1] for key in
                 ((step-1,"accepted"),(step,"gamma"),(step,"accepted"))]
        mid,end = rows(stages/str(step)/"momentum.csv")
        dt = float(end["dt_used"])
        assert float(mid["dt_used"])==dt and dual(b)==float(end["new_g"])
        for row,left,right in ((mid,n,g),(end,b,b)):
            def pressure(j):
                return sum((left[j][key]+right[j][key])/2 for key in ("pg","pt"))
            r = left[0]["r_cm"]
            # The residual averages in time before forming the dual mass.
            mass = sum((a["dm_g"]+b["dm_g"])/2 for a,b in zip(left,right))/2
            assert mass==float(row["eval_g"]) and int(row["face"])==k
            assert 4*math.pi*r*r*(pressure(0)-pressure(1))/mass==float(row["pressure"])
        fn,fg,fb = map(force,(n,g,b))
        # Use the independent closed form of the TR-BDF2 quadrature.
        tr = 1/math.sqrt(2)
        terms = {key:dt/dual(b)*(tr*(fn[key]+fg[key])/2+(1-tr)*fb[key]) for key in fn}
        total = float(ref["total_cm_s"])
        yield dict(step=step,face=k,dt_s=dt,total=total,**terms,
                   residual=total-math.fsum(terms.values()))


if __name__=="__main__":
    source,stages,out = map(Path,sys.argv[1:])
    data = fields(source/"zones.csv")
    budget = list(impulse(data,stages))
    out.mkdir()
    save(out/"impulse.csv",budget)
    save(out/"trace.csv",list(trace(data)))
