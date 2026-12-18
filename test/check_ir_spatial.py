"""Check projected moments, characteristic transport and periodic phase."""
from cmath import phase
from math import fsum, isfinite, pi, ulp
from pathlib import Path
import sys

from cloud_ledger_balance import rows
from cloud_spectrum import check
from compare_projection_window import records, save
from check_ir_escape_history import load, sweep
from ir_static_reference import quadrature


def piecewise(sample):
    """Independent mean over the last substep on the same annular grid.

    Use the same midpoint coefficients for each time slab as the
    characteristic integrator. Shift the observer back within the
    last slab and trace each ray without history compression.
    """
    medium = list(rows(sample/"medium.csv"))
    radii = [0.]+[d["r"] for d in medium]
    pin = {f:h for h,f in map(str.split,(sample/"prefix.sha256").read_text().splitlines())}
    clock,fields = load(sample/"history.csv",medium,list(records(sample/"run100.csv")),pin)
    for n in (1,2,4):
        times = [0.]
        slabs = []
        for i,(a,b) in enumerate(zip(clock,clock[1:])):
            for j in range(n):
                t = (j+.5)/n
                times.append(a+(b-a)*((j+1)/n))
                slabs.append([((1-t)*x+t*y,(1-t)*q+t*p) for (x,q),(y,p)
                              in zip(fields[i],fields[i+1],strict=True)])
        slabs.append(slabs[-1])
        def signal(t):
            shifted = [0.]+[v-times[1]*t for v in times[1:]]
            return fsum(sweep(radii,shifted,slabs,0,"recent"))
        def average(order):
            return fsum(w*signal(t) for t,w in quadrature(order))
        low,high = average(4),average(8)
        yield dict(steps=n,mean=high,relative_change=low/high-1,endpoint=signal(0))


def harmonic(parent,path):
    ref = {(r["source"],r["period"],r["rings"]):r for r in rows(parent/"reference.csv")}
    keys = ("source","rings","pieces","period","steps","segments")
    for old,r in zip(rows(parent/"errors.csv"),rows(path/"modes.csv"),strict=True):
        check(all(old[k]==r[k] for k in keys),"Harmonic cases differ")
        check(r["margin"]>0 and 0<=r["mismatch"]<=r["segments"]*ulp(1.),"Modal stage check")
        f = complex(r["real"],r["imag"])
        v = ref[r["source"],r["period"],r["rings"]]
        exact = complex(v["real"],v["imag"])
        disk = complex(v["ring_real"],v["ring_imag"])
        yield dict(**{k:int(r[k]) for k in keys},baseline=old["error"],error=abs(f/exact-1),
                   segment_error=abs(f/disk-1),magnitude=abs(f/exact),phase_deg=phase(f/exact)*180/pi)


def compare(parent,path):
    ref = next(rows(parent/"differences.csv"))["reference"]
    base = {(r["pieces"],r["steps"]):r["flux"] for r in rows(parent/"sweep.csv")}
    for r in records(path/"sweep.csv"):
        p,n = int(r["pieces"]),int(r["steps"])
        check(int(r["count"])==2*int(r["segments"])*(140*n*(1 if r["method"]=="be" else 2)
                                                -int(r["retries"])),"Missing sweep")
        check(0<=float(r["residual"])<=32*ulp(1.),"Local balance")
        if r["method"]=="tr" and r["cut"]=="1":
            check(int(r["tr_bad"])>0 and int(r["bad_steps"])>0,"Missing TR failure")
            continue
        check(float(r["margin"])>=0 and int(r["tr_bad"])==int(r["failed"])==0,
              "Nonphysical accepted history")
        if r["project"]=="1":
            continue
        f = float(r["flux"])
        if r["method"]=="retry" and r["cut"]=="1":
            check(int(r["retries"])==len(r["be_intervals"].split())>0,"Missing retry")
            control = float(r["matched_flux"])
            yield dict(model="retry",p=p,steps=n,flux=control,error=control/ref-1,cut=f,
                       change=f/control-1)
        elif r["method"]=="tr" and r["project"]=="0":
            yield dict(model="moments",p=p,steps=n,flux=f,error=f/ref-1,
                       cut="missing",change="missing")
            yield dict(model="standard",p=p,steps=n,flux=base[p,n],error=base[p,n]/ref-1,
                       cut="missing",change="missing")
    trials = list(rows(path/"paths.csv"))
    for a,b,c in zip(trials[::3],trials[1::3],trials[2::3],strict=True):
        check([r["cut"] for r in (a,b,c)]==[0,1,1] and b.get("capacity_failure")
              and "flux" not in b and c["reserve"]==1 and c["extra"]>0,"Capacity test")
        check(all(r["low"]>=0 and r["defect"]<=32*ulp(1.) and isfinite(r["peak"])
                  and r["steps"]==a["steps"] and r["capacity"]==a["capacity"]
                  for r in (a,b,c)),"Characteristic balance")
        yield dict(model="strips",p=int(a["capacity"]),steps=int(a["steps"]),
                   flux=a["flux"],error=a["flux"]/ref-1,cut=c["flux"],change=c["flux"]/a["flux"]-1)


if __name__=="__main__":
    parent,path,out,sample = map(Path,sys.argv[1:])
    out.mkdir()
    save(out/"errors.csv",harmonic(parent,path))
    save(out/"response.csv",compare(parent,path))
    slabs = {r["steps"]:r for r in piecewise(sample)}
    save(out/"slabs.csv",slabs.values())
    profile = []
    for r in rows(path/"paths.csv"):
        if r["cut"]==0:
            n = int(r["steps"])
            match = slabs[n]["mean"]
            profile.append(dict(capacity=int(r["capacity"]),steps=n,mean=match,
                                computed=r["flux"],relative=r["flux"]/match-1))
    save(out/"compression.csv",profile)
    # Retain the strict test result even when a case fails. The sweep
    # outputs and the independent reference must remain available.
    failed = False
    for r in records(out/"response.csv"):
        if r["model"]=="strips" and float(r["change"])!=0:
            print("FAIL, premature influence on surface flux",r)
            failed = True
    if failed:
        sys.exit(2)
