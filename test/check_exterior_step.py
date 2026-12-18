"""Compare IR transmission on the saved grid with retarded, extincted light."""
from decimal import Decimal, MIN_EMIN, localcontext
from itertools import groupby, product, zip_longest
from math import exp, fsum, pi
from pathlib import Path
import sys

from check_hot_background import C
from check_radiation_trace import GAMMA
from cloud_ir_chords import chords
from cloud_ledger_balance import consistent, rows
from cloud_spectrum import check
from compare_projection_window import save


def coefficients(steps):
    """Continuous path TR-BDF2 solution divided by material transmission.

    In distance units x=s/(c C2 dt), write the step response as
    exp(-x) sum(p[j] x^j/j!). An implicit stage with unit boundary
    prepends 1 to this array by integration along the path.
    """
    two = Decimal(2)
    g = two-two.sqrt()
    c = g/2
    b = (1-g)**2/(g*(2-g))
    end = []
    mean = [Decimal(0)]*(2*steps)
    for _ in range(steps):
        tr = [Decimal(1),*end]
        end = [Decimal(1),*(2*(1+b)*x-(1+2*b)*y
                           for x,y in zip_longest(tr,end,fillvalue=0))]
        for i,(x,y) in enumerate(zip_longest(tr,end,fillvalue=0)):
            mean[i] += ((1-c)*x+c*y)/steps
    return mean,end,c


def implicit_reference(r,chi,edge,seconds,steps):
    # At 64 steps the recurrence can grow as (3+4B)^64. Keep more
    # than its full decimal growth plus the binary64 output precision.
    with localcontext() as ctx:
        ctx.prec = 96
        ctx.Emin = MIN_EMIN
        mean,end,c = coefficients(steps)
        h = Decimal(C)*c*Decimal(seconds)/steps
        totals = [[] for _ in range(edge,len(r))]
        for i in range(edge-1):
            (area,lengths), = chords(r,i,0)
            depth = 0.
            x = Decimal(0)
            for k in range(edge-1,len(chi)):
                L = lengths[k-i]
                depth += L*chi[k]
                x += Decimal(L)/h
                a = b = Decimal(0)
                # Start with the exponential to avoid a large polynomial
                # times a floating-point zero on the longest paths.
                weight = (-x).exp()
                for j,(p,q) in enumerate(zip(mean,end,strict=True),1):
                    a += p*weight
                    b += q*weight
                    weight = weight*x/j
                scale = area*exp(-depth)/(pi*r[edge-1]**2)
                totals[k-edge+1].append((scale*float(a),scale*float(b)))
        return [tuple(map(fsum,zip(*v))) for v in totals]


def reference(r,chi,edge,seconds,nodes=0):
    """At each receiving sphere return mean and final powers per input power.

    edge is the one-based face number. The signal fills only the original
    projected disk, so geometrical dilution is already in the power ratio.
    """
    check(1<edge<len(r) and len(chi)+1==len(r) and seconds>0,"Bad source or clock")
    area = pi*r[edge-1]**2
    terms = [[] for _ in range(edge,len(r))]
    for i in range(edge-1):
        for ring,lengths in chords(r,i,nodes):
            depth = travel = 0.
            for k in range(edge-1,len(chi)):
                length = lengths[k-i]
                depth += length*chi[k]
                travel += length/C
                power = ring/area*exp(-depth)
                terms[k-edge+1].append((power*max(0.,1-travel/seconds),
                                        power if travel<=seconds else 0.,power))
    return [tuple(map(fsum,zip(*v))) for v in terms]


def compare(source,path):
    def first(name):
        return [r for r in rows(source/name) if (r["parts"],r["seq"],r["theta"])==(4,1,.5)]
    medium = first("medium.csv")
    beam, = first("beams.csv")
    edge = 1+int(max(m["k"] for m in medium if m["tie"]<1))
    r = [0.]+[m["r"] for m in medium]
    chi = [m["chi"] for m in medium]
    check(all(x>=0 for x in chi) and [m["k"] for m in medium]==list(range(1,len(r))),
          "Bad extinction or radial ordering")
    duration = 2*beam["h"]/(C*GAMMA)
    times = [(x-r[edge-1])/C for x in r[edge:]]
    reference_grid = reference(r,chi,edge,duration)
    # Refine only the geometry of the characteristic reference.
    coarse,fine = (reference(r,chi,edge,duration,m) for m in (16,64))
    faces = range(edge+1,len(r)+1)
    check(min(times)<duration<max(times),"Light front outside test domain")
    summary,profiles = [],[]
    implicit = {}
    groups = groupby(rows(path),lambda m:(m["pieces"],m["steps"]))
    for (layout,group),expected in zip(groups,product((1,4,16,64),(1,2,4,8,16,32,64)),strict=True):
        check(layout==expected,"Unexpected space or time resolution")
        p,n = expected
        if n not in implicit:
            implicit[n] = implicit_reference(r,chi,edge,duration,n)
        data = list(group)
        check([v["face"] for v in data]==list(faces) and all(
            v["source"]==edge and v["seconds"]==duration and
            v["loss"]==data[0]["loss"] and v["minimum_total"]==data[0]["minimum_total"]>0
            for v in data),"Missing shell or inconsistent beam data")
        ledger = data[-1]["mean"]+data[-1]["loss"]
        # Sum over ray areas and the two implicit stages per time step.
        consistent(ledger,1.,1.,2*edge*n+len(data)*p)
        trial = []
        for face,t,v,(avg,last,steady),a,b,(tr,final) in zip(
                faces,times,data,reference_grid,coarse,fine,implicit[n],strict=True):
            item = dict(pieces=p,steps=n,seconds=duration,face=face,r_cm=r[face-1],radial_s=t,
                        exact=avg,mean=v["mean"],error=v["mean"]-avg,
                        exact_end=last,end=v["last"],end_error=v["last"]-last,steady=steady,
                        exact16=a[0],exact64=b[0],implicit=tr,implicit_end=final,
                        temporal=tr-avg,spatial=v["mean"]-tr)
            if t>=duration:
                check(avg==a[0]==b[0]==0.,"Impossible characteristic arrival")
            trial.append(item)
        peak = max(trial,key=lambda v:abs(v["error"]))
        early = max((v for v in trial if v["radial_s"]>=duration),key=lambda v:abs(v["mean"]))
        front = max(trial,key=lambda v:abs(v["end_error"]))
        time = max(trial,key=lambda v:abs(v["temporal"]))
        path_error = max(trial,key=lambda v:abs(v["spatial"]))
        summary.append(dict(pieces=p,steps=n,source=edge,seconds=duration,
                            face=peak["face"],error=peak["error"],ahead=early["face"],
                            premature=early["mean"],end_face=front["face"],end_error=front["end_error"],
                            temporal=time["temporal"],time_face=time["face"],
                            spatial=path_error["spatial"],path_face=path_error["face"],
                            balance=ledger-1,min_total=data[0]["minimum_total"]))
        profiles.extend(trial)
    return summary,profiles


def characteristic(path,profiles):
    ref = [r for r in profiles if r["pieces"]==r["steps"]==1]
    groups = groupby(rows(path),lambda v:(v["capacity"],v["steps"]))
    for (layout,group),expected in zip(groups,product((0,2),(1,2,4,8,16,32,64)),strict=True):
        check(layout==expected,"Wrong characteristic schedule")
        cap,n = expected
        data = list(group)
        first = data[0]
        segments = (ref[0]["face"]-2)*len(ref)
        check(first["segments"]==segments and first["peak"]>=segments and
              1<=first["maxpieces"]<=first["peak"] and
              (not cap or first["maxpieces"]<=cap and first["peak"]<=segments*cap),
              "Unexpected history size")
        mean,end = [],[]
        for x,y in zip(data,ref,strict=True):
            check(x["face"]==y["face"] and x["source"]+1==ref[0]["face"] and
                  x["seconds"]==y["seconds"] and x["mean"]>=0 and x["last"]>=0,
                  "Wrong front or negative response")
            for k in ("stored","absorbed","peak","segments","maxpieces"):
                check(first[k]==x[k] and x[k]>=0,"Inconsistent history summary")
            if y["radial_s"]>=x["seconds"]:
                check(x["mean"]==x["last"]==0.,"Characteristic outside radial light cone")
            mean.append(x["mean"]-y["exact"])
            end.append(x["last"]-y["exact_end"])
        ledger = fsum([data[-1]["mean"],first["stored"],first["absorbed"]])
        consistent(ledger,1.,1.,segments+len(data)*n)
        peak = max(range(len(ref)),key=lambda i:abs(mean[i]))
        terminal = max(range(len(ref)),key=lambda i:abs(end[i]))
        if n==1:
            # A single update from a constant source has no history
            # projection between steps, only floating-point sums.
            consistent(mean[peak],0.,1.,len(ref)+first["source"])
            consistent(end[terminal],0.,1.,len(ref)+first["source"])
        yield dict(capacity=cap,steps=n,peak=int(first["peak"]),maxpieces=int(first["maxpieces"]),
                   mean_face=ref[peak]["face"],mean_error=mean[peak],
                   end_face=ref[terminal]["face"],end_error=end[terminal],
                   stored=first["stored"],absorbed=first["absorbed"],balance=ledger-1.)


if __name__=="__main__":
    source,path,front,out = map(Path,sys.argv[1:])
    summary,profiles = compare(source,path)
    out.mkdir()
    save(out/"arrival.csv",summary)
    save(out/"profiles.csv",profiles)
    save(out/"characteristic.csv",characteristic(front,profiles))
