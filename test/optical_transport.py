"""Prescribed outward transport on a fixed spherical grid, in cgs units.

The coefficients are tabulated in time. No hydrodynamic state is updated.
The characteristic calculation and the implicit donor use the same incoming
power, outgoing flux factors and volume source in each original shell.
"""
from bisect import bisect_right
from dataclasses import dataclass
from math import fsum, isfinite, pi, sqrt

from central_h2_budget import GAMMA, B, C2
from check_hot_background import C
from compare_cloud_states import shell_volume


class Linear:
    """Piecewise linear values and their exact segment integrals."""
    def __init__(self,t,y):
        if len(t)!=len(y) or len(t)<2 or not all(map(isfinite,(*t,*y))):
            raise ValueError("Invalid time series")
        self.t,self.y = t,y
        self.total = [0.]
        for i in range(1,len(t)):
            dt = t[i]-t[i-1]
            if dt<=0:
                raise ValueError("Unordered times")
            self.total.append(self.total[-1]+dt*(y[i]+y[i-1])/2)

    def index(self,x):
        if not self.t[0]<=x<=self.t[-1]:
            raise ValueError("Time outside data")
        return min(bisect_right(self.t,x)-1,len(self.t)-2)

    def __call__(self,x):
        i = self.index(x)
        return self.y[i]+(self.y[i+1]-self.y[i])*((x-self.t[i])/(self.t[i+1]-self.t[i]))

    def integral(self,x):
        i = self.index(x)
        return self.total[i]+(x-self.t[i])*(self.y[i]+self(x))/2

    def arrival(self,distance):
        """Invert the integrated speed, rationalizing the quadratic root."""
        if not 0<=distance<=self.total[-1]:
            raise ValueError("Characteristic extends outside data")
        if distance==self.total[-1]:
            return self.t[-1]
        i = min(bisect_right(self.total,distance)-1,len(self.t)-2)
        x = distance-self.total[i]
        v = self.y[i]
        slope = (self.y[i+1]-v)/(self.t[i+1]-self.t[i])
        return self.t[i]+2*x/(v+sqrt(v*v+2*slope*x))


# Four-point Gauss-Legendre integrates through degree seven. With linear
# speeds the characteristic radius is quadratic. A linear shell power
# times the fraction of volume already delivered is degree seven.
QUAD = tuple((sign*sqrt((3+side*2*sqrt(6/5))/7),(18-side*sqrt(30))/36)
             for side in (-1,1) for sign in (-1,1))


@dataclass
class Shell:
    inner: float
    outer: float
    speed: Linear
    source: Linear
    initial: float

    def __post_init__(self):
        self.volume = shell_volume(self.inner,self.outer)
        if not isfinite(self.initial) or self.initial<0:
            raise ValueError("Invalid starting energy")
        if self.speed.t!=self.source.t or not 0<min(self.speed.y)<=max(self.speed.y)<=C:
            raise ValueError("Inconsistent clock or outward speed")

    def trace(self,end):
        """Return entry time, flux multiplier and local power and energy terms."""
        v,s = self.speed,self.source
        a,b = self.inner,self.outer
        distance = v.integral(end)
        enter = v.arrival(distance-(b-a))
        power,energy = [],[s.integral(enter)]
        left = enter
        while left<end:
            right = min(v.t[v.index(left)+1],end)
            size = (right-left)/2
            for node,weight in QUAD:
                t = left+size*(node+1)
                r = b-(distance-v.integral(t))
                amount = weight*size*s(t)/self.volume
                power.append(amount*(4*pi*r*r))
                # Material emitted outside r has reached the outer face.
                energy.append(amount*(4*pi/3)*(b-r)*(b*b+b*r+r*r))
            left = right
        return enter,v(end)/v(enter),v(end)*fsum(power),fsum(energy)


def validate(incoming,shells):
    if not shells or any(cell.speed.t!=incoming.t for cell in shells):
        raise ValueError("Missing cells or mismatched times")
    if any(a.outer!=b.inner for a,b in zip(shells,shells[1:])):
        raise ValueError("Noncontiguous shells")


def retarded(incoming,shells,end):
    """Follow a signal back to the inner boundary. Require a complete path.

    The cumulative energy has an arbitrary constant for any initially
    present radiation. Differences after the first arrival cancel it.
    """
    validate(incoming,shells)
    t, gain = end,1.
    power, energy = [],[]
    for cell in reversed(shells):
        t,scale,local,delivered = cell.trace(t)
        power.append(gain*local)
        energy.append(delivered)
        gain *= scale
    return t,fsum([*power,gain*incoming(t)]),fsum([*energy,incoming.integral(t)])


def implicit(incoming,shells,*,parts=1,split=1,radial=False,observe=None):
    """Solve the conservative triangular donor equations with TR-BDF2.

    Each subcell inherits its parent's speed. Divide the initial energy
    and all material rates by volume. Report the power leaving each parent.
    An observer receives the parent interval, substep and subcell index,
    then the stored energies at entry, TR endpoint and BDF endpoint.
    """
    validate(incoming,shells)
    if min(parts,split)<1:
        raise ValueError("Missing subdivisions")
    cells = []
    for cell in shells:
        a,b = cell.inner,cell.outer
        left = a
        for i in range(1,split+1):
            right = b if i==split else a+(b-a)*(i/split)
            volume = shell_volume(left,right)
            dx = (right-left) if radial else volume/(4*pi*right**2)
            cells.append((cell,volume/cell.volume,dx))
            left = right
    u = [cell.initial*fraction for cell,fraction,_ in cells]
    def output(k):
        return [u[i]*cell.speed.y[k]/dx for i,(cell,_,dx) in enumerate(cells)
                if (i+1)%split==0]
    yield output(0)
    for k,(a,b) in enumerate(zip(incoming.t,incoming.t[1:]),1):
        dt = (b-a)/parts
        for sub in range(parts):
            start = a+dt*sub
            tr = start+GAMMA*dt/2
            end = b if sub==parts-1 else a+dt*(sub+1)
            left,right = incoming(tr),incoming(end)
            for i,(cell,fraction,dx) in enumerate(cells):
                # Both equations use the identical shared face power.
                speed = cell.speed(tr)/dx
                mean = (u[i]+GAMMA*dt/2*(left+fraction*cell.source(tr)))/(1+GAMMA*dt/2*speed)
                left = speed*mean
                initial = u[i]
                mid = 2*mean-u[i]
                history = mid+B*(mid-u[i])
                speed = cell.speed(end)/dx
                u[i] = (history+C2*dt*(right+fraction*cell.source(end)))/(1+C2*dt*speed)
                right = speed*u[i]
                if min(mean,mid,u[i])<0 or not isfinite(right):
                    raise ValueError("Invalid implicit radiation state")
                if observe is not None:
                    observe(k,sub,i,initial,mid,u[i])
        yield output(k)
