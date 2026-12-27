"""Offline conservative radial transport in the transparent stationary limit."""
from math import fsum, isfinite, sqrt
from pathlib import Path
import sys

from vacuum import advance, at, ledger, read, subdivide, times, write


def segments(y,widths,dt,left,right):
    # Ordered in light travel time from inlet to outlet. The latest
    # incoming radiation is nearest the inlet, hence reversed endpoints.
    yield dt,right,left
    prior,previous_width = left,0
    for i,(mean,width) in enumerate(zip(y,widths,strict=True)):
        jump = (mean-prior)*(width/(width+previous_width))
        # Bound both endpoints by their neighbouring means. A local
        # extremum or the lack of a downstream neighbour gives zero slope.
        following = y[i+1] if i+1<len(y) else mean
        if jump>0:
            jump = min(jump,max(following-mean,0.))
        else:
            jump = max(jump,min(following-mean,0.))
        yield width,mean-jump,mean+jump
        prior,previous_width = mean,width


def remap(y,widths,dt,left,right):
    """Translate and integrate shell overlaps in one pass. Return mean exit power."""
    if (len(y)!=len(widths) or not widths or not all(isfinite(x) and x>0 for x in [dt,*widths])
            or not all(isfinite(x) and x>=0 for x in [left,right,*y])):
        raise ValueError("Invalid light travel time or luminosity")
    # Exact binary widths for this reference calculation. Rounding
    # shell_width - dt to shell_width can lose the entire outlet bin.
    ratios = [t.as_integer_ratio() for t in [*widths,dt]]
    scale = max(d for _,d in ratios)
    ticks = [n*(scale//d) for n,d in ratios]
    target = iter(ticks)
    remaining = next(target)
    result = []
    amounts = []
    for width,a,b in segments(y,ticks[:-1],ticks[-1],left,right):
        available = width
        while available:
            take = min(available,remaining)
            # The exact integral of the linear profile uses its midpoint.
            start = 2*available-take
            left_weight = start/(2*width)
            right_weight = (2*width-start)/(2*width)
            amounts.append((take/ticks[len(result)])*(left_weight*a+right_weight*b))
            available -= take
            remaining -= take
            if remaining==0:
                result.append(fsum(amounts))
                amounts.clear()
                remaining = next(target,0)
    return result[:-1],result[-1]


def energy(y,tau):
    return fsum(v*t for v,t in zip(y,tau,strict=True))


def delayed(rows,a,b):
    """Integral of the time-linear inlet, steady before the initial sample."""
    def power(t):
        return at(rows,max(t,0.),"L162")
    knots = [a]+[r["seconds"] for r in rows if a<r["seconds"]<b]+[b]
    return fsum((v-u)*(power(u)+power(v))/2 for u,v in zip(knots,knots[1:]))


def compare(grid,rows):
    for n in (1,2,4,8,16):
        fine = subdivide(grid,n)
        travel = fsum(times(fine,True))
        exact = [delayed(rows,a["seconds"]-travel,b["seconds"]-travel)/
                 (b["seconds"]-a["seconds"]) for a,b in zip(rows,rows[1:])]
        for sub in (1,4):
            for method in ("outer","mean","linear","remap"):
                widths = times(fine,method!="outer")
                y = [rows[0]["L162"]]*len(widths)
                initial = energy(y,widths)
                outputs,losses = [],[]
                for a,b in zip(rows,rows[1:]):
                    dt = (b["seconds"]-a["seconds"])/sub
                    left,right = a["L162"],b["L162"]
                    def inlet(i):
                        return left+(right-left)*(i/sub)
                    emitted = []
                    for j in range(sub):
                        l,r = inlet(j),inlet(j+1)
                        if method=="remap":
                            y,flux = remap(y,widths,dt,l,r)
                            emitted.append(flux*dt)
                        else:
                            before = energy(y,widths)
                            y,_ = advance(y,widths,dt,l,r,slope=method=="linear")
                            emitted.append(before-energy(y,widths)+dt*(l+r)/2)
                    outputs.append(fsum(emitted)/(dt*sub))
                    losses.append(fsum(emitted)-(left+right)/2*dt*sub)
                err = [abs(x-z) for x,z in zip(outputs,exact,strict=True)]
                yield dict(method=method,split=n,substeps=sub,max_error=max(err),
                           peak=max(outputs),exact_peak=max(exact),low=min(outputs),exact_low=min(exact),
                           balance=fsum((energy(y,widths),-initial,*losses))/initial)


def sampled_exit(widths,sampled,clock):
    """Integrate at common reference times without advancing extra steps."""
    y = [sampled[0]["L162"]]*len(widths)
    i = 1
    amounts = []
    for a,b in zip(sampled,sampled[1:]):
        t,stop = a["seconds"],b["seconds"]
        new,flow = remap(y,widths,stop-t,a["L162"],b["L162"])
        prior = 0.
        while i<len(clock) and clock[i]<=stop:
            dt = clock[i]-t
            if clock[i]==stop:
                power = flow
            else:
                _,power = remap(y,widths,dt,a["L162"],at(sampled,clock[i],"L162"))
            amounts.append(dt*power-prior)
            yield fsum(amounts)/(clock[i]-clock[i-1])
            amounts.clear()
            prior = dt*power
            i += 1
        amounts.append((stop-t)*flow-prior)
        y = new


def cadence(grid,paths):
    """Keep one reference waveform while changing the clock used to sample it."""
    reference = paths["reference"]
    travel = fsum(times(grid,True))
    times_out = [r["seconds"] for r in reference]
    spans = list(zip(times_out,times_out[1:]))
    exact = [delayed(reference,a-travel,b-travel)/(b-a) for a,b in spans]
    decay_limit = (1+sqrt(2))*times(grid,False)[0]
    for name,clock in paths.items():
        if (clock[0]["seconds"]!=0 or clock[-1]["seconds"]!=reference[-1]["seconds"] or
            any(b["seconds"]<=a["seconds"] for a,b in zip(clock,clock[1:]))):
            raise ValueError("Expected increasing, matched clock spans")
        sampled = [dict(seconds=r["seconds"],L162=at(reference,r["seconds"],"L162"))
                   for r in clock]
        sparse = [delayed(sampled,a-travel,b-travel)/(b-a) for a,b in spans]
        for n in (1,2,4,8,16):
            fine = subdivide(grid,n)
            widths = times(fine,True)
            outputs = list(sampled_exit(widths,sampled,times_out))
            def error(x,z):
                return max(abs(v-w) for v,w in zip(x,z,strict=True))
            yield dict(label=name,steps=len(clock)-1,split=n,sampling=error(sparse,exact),
                       transport=error(outputs,sparse),total=error(outputs,exact),
                       original_dark_decay_risk_steps=sum(b["seconds"]-a["seconds"]>decay_limit
                                                          for a,b in zip(clock,clock[1:])))


if __name__=="__main__":
    root,curves,dest = map(Path,sys.argv[1:])
    _,_,state = read(root/"ck/ck_000003629.h5",precise=True,include_h2=False)
    paths = {}
    for r in ledger(curves):
        paths.setdefault(r["label"],[]).append(dict(seconds=float(r["seconds"]),L162=float(r["L162"])))
    grid = state["r"][162:170]
    write(dest/"remap.csv",list(compare(grid,paths["reference"])))
    write(dest/"remap-clocks.csv",list(cadence(grid,paths)))
