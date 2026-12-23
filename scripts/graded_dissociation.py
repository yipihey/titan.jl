"""Separate changes in shell mass, specific chemical source and transport."""
import csv
from math import fsum, isfinite
from pathlib import Path
import sys

from central_h2_budget import tracer_change
from compare_line_profiles import write_table
from graded_front import budgets
from graded_ledger import read


def profiles(path,logn):
    with path.open() as f:
        data = [r for r in csv.DictReader(f) if int(r["logn"])==logn and int(r["shell"])>0]
    mass,rate = ([r for r in data if r["field"]==k] for k in ("mass_g","net_molecules_s"))
    if len(mass)!=101:
        raise ValueError("Expected 101 common shells")
    for k,(m,r) in enumerate(zip(mass,rate,strict=True),1):
        if int(m["shell"])!=k or m["shell"]!=r["shell"] or m["r_cm"]!=r["r_cm"]:
            raise ValueError("Shell mismatch")
        a,b,c,d = (float(row[key]) for row in (m,r) for key in ("base","fine"))
        if not all(map(isfinite,(a,b,c,d))) or min(a,b)<=0:
            raise ValueError("Invalid mass or source")
        # Symmetric product difference. No choice of a reference grid
        # for the cross term. Destruction corresponds to negative R.
        yield dict(shell=k,r_cm=float(m["r_cm"]),m0=a,m1=b,R0=c,R1=d,
                   mass_term=(b-a)*(c/a+d/b)/2,specific_term=(d/b-c/a)*(a+b)/2)


def common_budget(folder,nz):
    # Reuse clock, interval, and per-shell continuity checks.
    list(budgets(folder))
    width = {101:1,137:2}[nz]
    raw = read(folder/"front.csv")
    step = {101:545,137:547}[nz]
    if any(r["step"]!=step for r in raw):
        raise ValueError("Wrong crossing")
    for n in (1,2,4):
        rows = [r for r in raw if r["bins"]==n]
        if len(rows)!=14*n*width:
            raise ValueError("Wrong shell count")
        for k in range(17,31):
            group = [r for r in rows if (k-1)*width<r["k"]<=k*width]
            if len(group)!=n*width:
                raise ValueError("Incomplete common shell")
            before = [r for r in group if r["bin"]==1]
            after = [r for r in group if r["bin"]==n]
            m0 = fsum(r["initial_g"] for r in before)
            m1 = fsum(r["final_g"] for r in after)
            x0 = fsum(r["initial_g"]*r["initial_x"] for r in before)/m0
            x1 = fsum(r["final_g"]*r["final_x"] for r in after)/m1
            dt = fsum(r["dt"] for r in group if r["k"]==k*width)
            terms = (fsum(r[field] for r in group) for field in ("dm_g","adv_g","mix_g","chem_g"))
            change = tracer_change(m0,x0,m1,x1,*terms)
            yield dict(nz=nz,bins=n,shell=k,dt=dt,m0=m0,m1=m1,x0=x0,x1=x1,
                       T1=fsum(r["final_g"]*r["final_T"] for r in after)/m1,**change)


if __name__=="__main__":
    mode,*paths = sys.argv[1:]
    if mode=="profile":
        path,level = paths
        rows = list(profiles(Path(path),int(level)))
    elif mode=="budget":
        rows = [r for nz,p in zip((101,137),paths,strict=True) for r in common_budget(Path(p),nz)]
    else:
        raise ValueError("Expected profile or budget")
    write_table(sys.stdout,rows)
