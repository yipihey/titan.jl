"""Independent retarded boundary response for the illuminated exterior replay."""
from bisect import bisect_right
from itertools import accumulate, pairwise
from math import exp, fsum, isfinite, pi
from pathlib import Path
import sys

from check_hot_background import C
from cloud_ir_chords import chords
from cloud_ir_profile import weights
from cloud_ledger_balance import rows
from cloud_spectrum import check
from compare_projection_window import records, save


def response(clock, travel, rates, signal):
    """Integrate a signed step function over each receiving interval.

    travel contains cumulative delays including zero. rates[k][s] is the
    extinction per second in shell k during interval s. The shell and
    stage crossings partition emission times into affine optical depths.
    """
    intervals = list(pairwise(clock))
    delay = travel[-1]
    if delay >= clock[-1]:
        return [(0.,0.) for _ in intervals]
    cuts = sorted({t-d for t in clock for d in travel if 0<=t-d<=clock[-1]-delay})

    def depth(t):
        return fsum(rate*max(0.,min(t+b,end)-max(t+a,start))
                    for (a,b),shell in zip(pairwise(travel),rates,strict=True)
                    for (start,end),rate in zip(intervals,shell,strict=True))

    tau = {x:depth(x) for x in cuts}
    integral = [0.]*len(intervals)
    for a,b in pairwise(cuts):
        t = (a+b)/2
        i = bisect_right(clock,t)-1
        j = bisect_right(clock,t+delay)-1
        integral[j] += signal[i]*(b-a)*exp(-min(tau[a],tau[b]))*weights(abs(tau[a]-tau[b]))[0]
    out = []
    for (start,end),value in zip(intervals,integral,strict=True):
        t = end-delay
        # Left limit at the receiver, including exact step arrivals.
        last = 0. if t<=0 else signal[sum(x<t for x in clock)-1]*exp(-tau[t])
        out.append((value/(end-start),last))
    return out


def reference(source,incident):
    data = list(rows(incident))
    edge, = {int(x["face"]) for x in data}
    times = data[::edge-1]
    check([(a["seq"],a["theta"],a["ray"]) for a in data]==[
        (s,t,i) for s in range(1,5) for t in (.5,1.) for i in range(1,edge)],"Unexpected rays")
    clock = list(accumulate((a["seconds"] for a in times),initial=0.))
    cells = [a for a in rows(source/"medium.csv") if a["parts"]==4]
    n = len(cells)//len(times)
    r = [0.]+[x["r"] for x in cells[:n]]
    for j,x in enumerate(cells):
        k = j%n+1
        a = times[j//n]
        check((x["seq"],x["theta"],x["k"],x["r"])==(a["seq"],a["theta"],k,r[k]),
              "Inconsistent stage geometry")
    rates = [[a["chi"]*C for a in cells[k::n]] for k in range(edge-1,n)]
    expected = {(s,j):[0.,0.] for s in range(1,len(times)+1) for j in range(edge,n+2)}
    for i in range(edge-1):
        (area,lengths), = chords(r,i,0)
        weight = area/(pi*r[edge-1]**2)
        travel = [0.]
        signal = [x["total"]-data[i]["total"] for x in data[i::edge-1]]
        for s,x in enumerate(signal,1):
            expected[s,edge][0] += weight*x
        for k,length in enumerate(lengths[edge-1-i:],1):
            travel.append(travel[-1]+length/C)
            if travel[-1]>=clock[-1]:
                break
            values = response(clock,travel,rates[:k],signal)
            for s,(mean,last) in enumerate(values,1):
                pair = expected[s,edge+k]
                pair[0] += weight*mean
                pair[1] += weight*last
    peak = max(abs(expected[s,edge][0]) for s in range(1,len(times)+1))
    check(peak>0,"No incident change")
    return edge,clock,r,expected,peak


def compare(source,incident,trial,out):
    edge,clock,r,ref,peak = reference(source,incident)
    values = {}
    for x in records(trial):
        mode = x.pop("mode")
        a = {k:float(v) for k,v in x.items()}
        key = mode,a["cap"],a["stage"],a["face"]
        check(key not in values and all(map(isfinite,a.values())),"Bad record")
        values[key] = a
    cases = (0,2,4,8,16)
    check(len(values)==len(cases)*4*8*(len(r)-edge),"Incomplete replay")
    full_peak = max(abs(a["mean"]) for (m,cap,s,j),a in values.items()
                    if m=="variable" and cap==0)
    summary,detail = [],[]
    for cap in cases:
        for mode in ("paired","delta"):
            errors = []
            counts = []
            full_counts = []
            full_error = []
            budgets = []
            merges = []
            for (s,j),(mean,last) in ref.items():
                if j==edge:
                    continue
                delta = values["delta",cap,s,j]
                check(delta==values["double",cap,s,j],"Signed offset altered a result")
                var = values["variable",cap,s,j]
                fixed = values["fixed",cap,s,j]
                pair = mode=="paired"
                paths = (var,fixed) if pair else (delta,)
                counts.append(sum(a["pieces"] for a in paths))
                # The signed response alone cannot reconstruct the bright
                # field. Charge both histories for that comparison.
                full_counts.append(var["pieces"] if pair else fixed["pieces"]+delta["pieces"])
                reconstructed = var["mean"] if pair else fixed["mean"]+delta["mean"]
                full_error.append(abs(reconstructed-values["variable",0,s,j]["mean"]))
                for a in paths:
                    if a["scale"]:
                        budgets.append(abs(a["balance"])/a["scale"])
                        merges.append(abs(a["projection"])/a["scale"])
                    else:
                        check(a["projection"]==a["balance"]==0,"Nonzero dark budget")
                def get(key):
                    return var[key]-fixed[key] if pair else delta[key]
                check(abs(get("incoming")-ref[s,edge][0])<1e-14,"Changed input")
                early = clock[s] < clock[1]+(r[j-1]-r[edge-1])/C
                check(not early or mean==last==0,"Reference outside light cone")
                row = dict(cap=cap,mode=mode,stage=s,face=j,early=int(early),
                           mean=get("mean"),exact=mean,last=get("last"),end_exact=last)
                errors.append(row)
                if max(abs(x) for x in (mean,last,row["mean"],row["last"]))>0:
                    detail.append(row)
            worst = max(errors,key=lambda a:abs(a["mean"]-a["exact"]))
            summary.append(dict(cap=cap,mode=mode,pieces=int(max(counts)),peak=peak,
                mean=abs(worst["mean"]-worst["exact"])/peak,stage=worst["stage"],face=worst["face"],
                last=max(abs(a["last"]-a["end_exact"]) for a in errors)/peak,
                early=max(abs(a["mean"]) for a in errors if a["early"])/peak,
                budget=max(budgets),projection=max(merges),full_pieces=int(max(full_counts)),
                full_mean=max(full_error)/full_peak))
    out.mkdir()
    save(out/"summary.csv",summary)
    save(out/"signal.csv",detail)


if __name__=="__main__":
    compare(*map(Path,sys.argv[1:]))
