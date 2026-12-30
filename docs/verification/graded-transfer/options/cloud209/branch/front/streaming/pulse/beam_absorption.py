"""Independent characteristic benchmark for initial and incident group-2 light."""
from bisect import bisect_right
from math import exp, expm1, fsum, isfinite, sqrt

from retarded import linear


def depth(clock,rate,a,b):
    """Integrate c rho kappa_abs over the part of the ray inside one shell."""
    return fsum(linear(clock[i],clock[i+1],rate[i],rate[i+1],a,b)
                for i in range(bisect_right(clock,a)-1,bisect_right(clock,b,hi=len(clock)-1)))


def trace(grid,initial,clock,power,rates,sub=1):
    """Return absorbed and remaining energies by zone plus total escaped energy.

    x is radial distance from the inlet in light seconds. A ray is labeled
    by the time y=t-x. Negative y represents radiation present at t=0.
    """
    n = len(initial)
    if (not n or len(grid)!=n+1 or grid[0]!=0 or len(clock)<2 or clock[0]!=0
            or len(clock)!=len(power) or len(rates)!=n or any(len(k)!=len(clock) for k in rates)
            or not isinstance(sub,int) or sub<1
            or any(a>=b for arr in (grid,clock) for a,b in zip(arr,arr[1:]))
            or any(not isfinite(x) or x<0 for seq in (grid,initial,clock,power,*rates) for x in seq)):
        raise ValueError("invalid beam input")
    stop = clock[-1]
    # At these breakpoints a ray changes starting/final shell or crosses a
    # face at a new opacity interval. Integrate each smooth piece separately.
    cuts = sorted({t-x for t in clock for x in grid})
    amounts = [[] for _ in range(2*n+1)]
    def ray(y,w):
        if y<0:
            j = bisect_right(grid,-y)-1
            flux = initial[j]/(grid[j+1]-grid[j])
        else:
            j = 0
            k = bisect_right(clock,y)-1
            f = (y-clock[k])/(clock[k+1]-clock[k])
            flux = (1-f)*power[k]+f*power[k+1]
        energy = w*flux
        for i in range(j,n):
            a,b = max(0.,y+grid[i]),min(stop,y+grid[i+1])
            tau = depth(clock,rates[i],a,b)
            amounts[i].append(-energy*expm1(-tau))
            energy *= exp(-tau)
            if b==stop:
                amounts[n+i].append(energy)
                return
        amounts[-1].append(energy)
    for lo,hi in zip(cuts,cuts[1:]):
        h = (hi-lo)/(2*sub)
        for part in range(sub):
            mid = lo+(2*part+1)*h
            delta = h*sqrt(3/5)
            ray(mid-delta,5*h/9)
            ray(mid,8*h/9)
            ray(mid+delta,5*h/9)
    sums = list(map(fsum,amounts))
    return sums[:n],sums[n:2*n],sums[-1]
