"""Vacuum travel times of the outward optical donor on a fixed spherical grid."""
from itertools import groupby
from math import exp, fsum, pi, sqrt, ulp
from pathlib import Path
import sys

from check_hot_background import C
from cloud_prefix import check_estimates, pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, shell_volume
from compare_projection_window import records, save


def transit(a,b,h):
    """Mean residence times for a cell-average donor and constant r²E."""
    check(0 < h <= 1, "Expected a positive outward flux factor")
    return shell_volume(a,b)/(4*pi*b*b*C*h), (b-a)/(C*h)


def escaped(times,t):
    """Exit probability by t for consecutive exponential holding times.

    Uniformize the one-way chain at the fastest transfer rate. Include a
    final absorbing state. Positive Poisson weights avoid cancellation
    when adjacent cells have nearly equal residence times.
    """
    check(times and all(0 < v < float("inf") for v in times) and 0<=t<float("inf"),
          "Invalid pulse interval")
    shortest = min(times)
    p = [shortest/v for v in times]
    mean = t/shortest
    weight = exp(-mean)
    check(weight>0, "Pulse grid requires a centred Poisson sum")
    state = [1.] + [0.]*len(times)
    total, n = [], 0
    while True:
        total.append(weight*state[-1])
        n += 1
        weight *= mean/n
        # Subsequent ratios decrease. Bound the neglected probability by
        # a geometric series with the next ratio and stop at one ulp of 1.
        if mean<n+1 and weight/(1-mean/(n+1)) <= ulp(1.):
            return fsum(total)
        for i in reversed(range(len(p))):
            moved = p[i]*state[i]
            state[i+1] += moved
            state[i] -= moved


def pulse(radius, factors, parts):
    check(len(radius)==len(factors)+1 and parts>=1,"Inconsistent path")
    times = []
    for a,b,h in zip(radius[:-1],radius[1:],factors,strict=True):
        start = a
        for i in range(1,parts+1):
            end = b if i==parts else a+(b-a)*(i/parts)
            times.append(transit(start,end,h))
            start = end
    donor, radial = zip(*times)
    light = (radius[-1]-radius[0])/C
    return dict(parts=parts,light_s=light,donor_s=fsum(donor),radial_s=fsum(radial),
                sigma_s=sqrt(fsum(t*t for t in donor)),
                early=escaped(donor,light) if parts==1 else None,
                radial_early=escaped(radial,light) if parts==1 else None)


def audit(source, table, out):
    steps = range(1902,1913)
    pin = source/"pin"
    pinned_provenance(source,pin/"prefix.sha256",steps)
    data = iter(records(table))
    groups = iter(groupby(records(pin/"step_errors.csv"),lambda r:int(r["step"])))
    solver = iter(records(pin/"solver.csv"))
    path, controls = [], []
    for step in steps:
        _,_,state = read(checkpoint(source,step),precise=True)
        r = state["r"]
        if step==steps.start:
            grid = r
        check(r==grid,"Grid moved")
        factors, errors = [], []
        for k in range(46,66):
            m = {key:float(x) for key,x in next(data).items()}
            check((m["step"],m["k"],m["r"],m["E"],m["stored"])==
                  (step,k,r[k],state["E_2"][k-1],state["F_2"][k]),"Wrong face or state")
            check(m["tie"]==1 and 0<m["h"]<=1 and m["target"]==C*(m["h"]*m["E"])>0,
                  "Not an outward optical donor")
            factors.append(m["h"])
            errors.append(abs(m["stored"]/m["target"]-1))
        # Enter the region at the outer edge of shell 46.
        for parts in (1,2,4,8,16):
            path.append(dict(step=step,min_h=min(factors),max_h=max(factors),
                             max_flux_gap=max(errors),**pulse(r[46:66],factors[1:],parts)))
        if step!=steps.start:
            i,rows = next(groups)
            costs = next(solver)
            chosen = list(rows)
            check(i==step==int(costs["step"]),"Out-of-order controller trace")
            check_estimates(chosen,costs)
            for a in chosen:
                k = int(a["k"])
                check(a["family"]=="E" and int(a["component"])==2 and 46<k<=65 and
                      float(a["before"])==previous["E_2"][k-1],"Changed limiting coordinate")
                if a["accepted"]=="true":
                    check(float(a["after"])==state["E_2"][k-1],"Changed endpoint")
                donor,radial = transit(r[k-1],r[k],factors[k-46])
                controls.append(dict(step=step,accepted=a["accepted"],shell=k,
                                     dt_s=float(a["dt_s"]),score=float(a["value"]),
                                     light_s=(r[k]-r[k-1])/C,donor_s=donor,radial_s=radial))
        previous = state
    check(all(next(stream,None) is None for stream in (groups,solver,data)),"Extra samples")
    out.mkdir()
    save(out/"transit.csv",path)
    save(out/"controller.csv",controls)


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:]))
