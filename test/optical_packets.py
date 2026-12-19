"""Integrate a shell's volume sources and true absorption on outward rays.

The label of a ray is its launch time at the inner boundary. At any
later time, a small launch interval du occupies a radial width W du.
The packet then carries J du erg, where J = W 4πr² E. Ordinary power
at a crossing is J divided by the derivative of crossing time w.r.t. u.
"""
from dataclasses import dataclass, field
from math import exp, expm1, fsum, pi

from optical_transport import Linear, QUAD, Shell, validate


def nodes(left,right,rule):
    h = (right-left)/2
    for x,w in rule:
        yield left+h*(1+x),h*w


def composite(parts):
    """Refine the launch-time and within-cell quadratures together."""
    if parts<1:
        raise ValueError("Expected a positive subdivision count")
    return tuple(((2*i+1+x)/parts-1,w/parts) for i in range(parts) for x,w in QUAD)


@dataclass
class Layer(Shell):
    removal: Linear
    opacity: Linear

    def __post_init__(self):
        super().__post_init__()
        for rate in (self.removal,self.opacity):
            if rate.t!=self.speed.t or min(rate.y)<0:
                raise ValueError("Inconsistent time grid or negative coefficient")

    def entry(self,end):
        v = self.speed
        return v.arrival(v.integral(end)-(self.outer-self.inner))

    def propagate(self,start,end,jacobian,power,rule=QUAD):
        """Advance one packet to the next face or time boundary.

        Split at coefficient knots. A photon present at s has probability
        -expm1(-integral_s^t removal) of being absorbed before t. This
        form retains small deposition even when survival rounds to one.
        """
        v,k = self.speed,self.removal
        width = jacobian*v(start)
        origin = v.integral(start)
        left = start
        while left<end:
            right = min(end,v.t[v.index(left)+1])
            distance = k.integral(right)
            depth = distance-k.integral(left)
            absorbed = [-expm1(-depth)*power]
            surviving = [exp(-depth)*power]
            for t,w in nodes(left,right,rule):
                r = self.inner+(v.integral(t)-origin)
                q = width*w*4*pi*r*r*self.source(t)/self.volume
                depth = distance-k.integral(t)
                absorbed.append(-expm1(-depth)*q)
                surviving.append(exp(-depth)*q)
            power = fsum(surviving)
            if power<0:
                raise ValueError("Negative transported energy")
            yield left,right,power,fsum(absorbed)
            left = right


def departures(layers,end):
    times = [end]
    for cell in reversed(layers):
        times.append(cell.entry(times[-1]))
    return times[::-1]


def transmitted(incoming,layers,end,rule=QUAD):
    """Instantaneous flux along a complete path ending at time end."""
    validate(incoming,layers)
    times = departures(layers,end)
    power = incoming(times[0])
    for cell,start,stop in zip(layers,times[:-1],times[1:],strict=True):
        for _,_,power,_ in cell.propagate(start,stop,1.,power,rule):
            pass
        power *= cell.speed(stop)/cell.speed(start)
    return power


@dataclass
class Ledger:
    # Accumulate separately, including absorbed energy and carried energy.
    initial: list = field(default_factory=list)
    final: list = field(default_factory=list)
    heat: list = field(default_factory=list)
    outgoing: list = field(default_factory=list)
    weighted: list = field(default_factory=list)


def launch_grid(layers,begin,end):
    """Partition launch time at every face encounter with a data knot."""
    earliest = departures(layers,begin)[0]
    grid = {earliest,end}
    for knot in layers[0].speed.t:
        if earliest<knot<=end:
            grid.add(knot)
            # Trace each face event upstream. An event may precede
            # the available boundary history on the innermost faces.
            for j in range(len(layers)-1,-1,-1):
                t = knot
                for i in range(j,-1,-1):
                    cell = layers[i]
                    if cell.speed.integral(t)-cell.speed.integral(earliest)<=cell.outer-cell.inner:
                        break
                    t = cell.entry(t)
                else:
                    grid.add(t)
    return sorted(grid)


def budgets(incoming,layers,begin,end,rule=QUAD):
    """Integrate powers and absorption over a common observation window.

    Both window ends must be knots so every packet crossing an endpoint
    has its energy recorded there. Require full paths even at begin.
    """
    validate(incoming,layers)
    if begin>=end or begin not in incoming.t or end not in incoming.t:
        raise ValueError("Expected ordered window endpoints at data knots")
    grid = launch_grid(layers,begin,end)
    data = [Ledger() for _ in layers]
    for a,b in zip(grid,grid[1:]):
        for t,weight in nodes(a,b,rule):
            jacobian,power = 1.,incoming(t)
            for cell,ledger in zip(layers,data):
                v = cell.speed
                distance = v.integral(t)+(cell.outer-cell.inner)
                inside = distance>=v.integral(end)
                stop = end if inside else v.arrival(distance)
                for left,right,power,heat in cell.propagate(t,stop,jacobian,power,rule):
                    if left>=begin:
                        ledger.heat.append(weight*heat)
                    if right==begin:
                        ledger.initial.append(weight*power)
                if inside:
                    ledger.final.append(weight*power)
                    break
                if stop>=begin:
                    ledger.outgoing.append(weight*power)
                    ledger.weighted.append(weight*power*cell.opacity(stop))
                jacobian *= v(t)/v(stop)
                t = stop

    entering = incoming.integral(end)-incoming.integral(begin)
    for cell,ledger in zip(layers,data):
        source = cell.source.integral(end)-cell.source.integral(begin)
        output = fsum(ledger.outgoing)
        initial,final = fsum(ledger.initial),fsum(ledger.final)
        heat = fsum(ledger.heat)
        residual = fsum([entering,source,initial,-final,-output,-heat])
        yield dict(incoming=entering,source=source,initial=initial,final=final,
                   outgoing=output,absorbed=heat,weighted=fsum(ledger.weighted),
                   residual=residual)
        entering = output
