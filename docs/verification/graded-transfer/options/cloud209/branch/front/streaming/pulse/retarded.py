"""Conservative outward radial transport with prescribed shell powers, offline only."""
from math import fsum, isfinite, sqrt


def linear(a,b,left,right,lo,hi):
    """Integral of linear power on [a,b] intersected with [lo,hi]."""
    start,stop = max(a,lo),min(b,hi)
    if start>=stop:
        return 0.
    f = ((start-a)+(stop-a))/(2*(b-a))
    return (stop-start)*((1-f)*left+f*right)


def emitted(a,b,left,right,r,s,lo,hi):
    """Source energy with retarded coordinate lo < t - radius/c < hi.

    Radii r,s are in light seconds. Total shell power varies linearly
    from left to right and is distributed uniformly per unit volume.
    """
    if hi<=a-s or lo>=b-r:
        return 0.
    # The time integral has degree <= 2 between clipping points.
    # Three-point Gauss integration is exact including the x² volume factor.
    cuts = [r]+sorted(x for x in (a-lo,a-hi,b-lo,b-hi) if r<x<s)+[s]
    def integrand(x):
        return x*x*linear(a,b,left,right,lo+x,hi+x)
    def part(u,v):
        half = (v-u)/2
        m = u+half
        h = half*sqrt(3/5)
        return half*(5*(integrand(m-h)+integrand(m+h))+8*integrand(m))/9
    return 3*fsum(part(u,v) for u,v in zip(cuts,cuts[1:]))/((s-r)*(s*s+s*r+r*r))


class RadialHistory:
    """Initial energy is uniform per radial length within each shell.

    Records expire once their last possible contribution exits the grid.
    Initial powers are [boundary luminosity, net shell 1, ..., net shell n].
    With absorption= on advance, supply unsunk endpoint powers and one
    nonnegative inverse time per shell. The stored history retains net powers.
    """
    def __init__(self,grid,stored,powers):
        if (not stored or len(grid)!=len(stored)+1 or grid[0]<0 or
                any(r>=s for r,s in zip(grid,grid[1:])) or
                not all(isfinite(v) and v>=0 for v in (*grid,*stored))):
            raise ValueError("invalid radial grid or initial energies")
        self.grid = tuple(grid)
        self.initial = tuple(stored)
        self.powers = self.validate(powers)
        self.t = 0.
        self.records = []

    def validate(self,powers):
        if len(powers)!=len(self.grid) or not all(map(isfinite,powers)) or powers[0]<0:
            raise ValueError("invalid boundary or sources")
        return tuple(powers)

    def energy(self,lo,hi,face=None):
        # All energies are independently projected from emission coordinates.
        grid = self.grid if face is None else self.grid[:face+1]
        def contributions():
            for r,s,e in zip(grid,grid[1:],self.initial):
                yield e*max(0.,min(-r,hi)-max(-s,lo))/(s-r)
            for a,b,p,q in self.records:
                yield linear(a,b,p[0],q[0],lo+grid[0],hi+grid[0])
                for j,(r,s) in enumerate(zip(grid,grid[1:]),1):
                    if p[j] or q[j]:
                        yield emitted(a,b,p[j],q[j],r,s,lo,hi)
        return fsum(contributions())

    def advance(self,t,powers,*,faces=False,absorption=None):
        powers = self.validate(powers)
        if not isfinite(t) or t<=self.t:
            raise ValueError("require increasing local time")
        if absorption is not None:
            if len(absorption)!=len(self.initial) or not all(isfinite(v) and v>=0 for v in absorption):
                raise ValueError("invalid absorption rates")
            # Outward flow makes the endpoint response lower triangular.
            # The trial source in each shell still lacks its own sink.
            trial = list(powers)
            self.records.append((self.t,t,self.powers,trial))
            try:
                for j,(r,s,k) in enumerate(zip(self.grid[:-1],self.grid[1:],absorption,strict=True),1):
                    free = self.energy(t-s,t-r,j)
                    response = emitted(self.t,t,0.,1.,r,s,t-s,t-r)
                    stored = free/(1+k*response)
                    if not isfinite(stored) or stored<0:
                        raise ValueError("invalid implicit radiation energy")
                    trial[j] -= k*stored
                powers = self.validate(trial)
            finally:
                self.records.pop()
        self.records.append((self.t,t,self.powers,powers))
        edge = self.grid[-1]
        # A photon emitted downstream of a face can share the same
        # retarded coordinate but cannot cross that face from inside.
        escaped = ([self.energy(self.t-x,t-x,j) for j,x in enumerate(self.grid)]
                   if faces else self.energy(self.t-edge,t-edge))
        self.t,self.powers = t,powers
        self.records = [record for record in self.records if record[1]-self.grid[0]>t-edge]
        stored = [self.energy(t-s,t-r) for r,s in zip(self.grid,self.grid[1:])]
        return stored,escaped
