"""Locate one enclosed gas mass at successive cell centres on the fixed mesh."""
import csv
from functools import lru_cache
from pathlib import Path
import sys

from cold import terms
from compare import rows
from force_window import saved_frames
from profiles import checkpoint, MSUN, RSUN


def bracket(before, after, target):
    if not before < target <= after:
        raise ValueError("unbracketed mass")
    return (target-before)/(after-before)


def path(root, last, target):
    # Scout in Float32 Explorer frames. Confirm each crossing in Float64
    # checkpoints before using any timing, temperature or power.
    times = {int(r["step"]):(float(r["time_s"]),float(r["time_lo_s"]))
             for r in rows(root/"solver.csv") if 6603<=int(r["step"])<=last}
    @lru_cache(maxsize=8)
    def state(i):
        return checkpoint(root,i,209,("m","r","u","rho","T"))[1]
    def centre(i,k):
        m = state(i)[0]
        return (m[k]+m[k+1])/2
    k = 147
    origin = previous = start = None
    for i,t,f in saved_frames(root,6603,last):
        if times[i][0]!=t:
            raise ValueError("frame clock")
        while k>=132 and (i == last or (10**f["logm_o"][k-1]+10**f["logm_o"][k])*MSUN/2 >= target):
            if centre(i,k)<target:
                break
            j = i
            while j>6603 and centre(j-1,k)>=target:
                j -= 1
            if j==6603:
                raise ValueError("missing earlier sample")
            a,b = state(j-1),state(j)
            if a[1]!=b[1]:
                raise ValueError("grid changed")
            frac = bracket(centre(j-1,k),centre(j,k),target)
            def at(x,y):
                return x+frac*(y-x)
            if origin is None:
                origin = times[j-1]
            def elapsed(step):
                h,l = times[step]
                return (h-origin[0]) + (l-origin[1])
            sec = at(elapsed(j-1),elapsed(j))
            if start is None:
                start = sec
            if previous is not None and sec<=previous:
                raise ValueError("non-inward path")
            previous = sec
            g,kin,visc,_,dt = (at(x,y) for x,y in zip(terms(a[:4],k),terms(b[:4],k)))
            yield [target/MSUN,k+1,j-1,j,frac,sec-start,a[1][k]/RSUN,a[1][k+1]/RSUN,
                   a[4][k],b[4][k],at(a[4][k],b[4][k]),g,kin,visc,dt]
            k -= 1
    if k>=132:
        raise ValueError("missing final crossing")


if __name__=="__main__":
    base,screen = map(Path,sys.argv[1:])
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("source mass_Msun shell left right fraction seconds inner_Rsun outer_Rsun T_left T_right T_K gravity kinetic viscosity transit_s".split())
    for anchor,step in [(base,7114),(screen,7274)]:
        _,(m,) = checkpoint(anchor,step,209,("m",))
        target = (m[132]+m[133])/2
        runs = [("reference",base,7126),("screen",screen,7126)] if anchor==base else [("screen",screen,7274)]
        for label,root,last in runs:
            for record in path(root,last,target):
                writer.writerow([label,*record])
