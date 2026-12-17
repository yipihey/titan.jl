"""Independent characteristic integral for the two faces of one IR shell.

Use cloud_ir_faces.jl records. Hold the old half-chord histories and
effective coefficients piecewise constant. Integrate rays directly in
total intensity units, without using the solver's paired differences.
Zero subdivisions uses one exact mean length per annulus. Positive N
uses N midpoint nodes in tangent height, weighted by projected area.
"""
import csv
from itertools import groupby
import math
from pathlib import Path
import struct
import sys


def stages(folder):
    with (folder/"faces.csv").open() as f:
        for key, group in groupby(csv.DictReader(f), lambda x: int(x["id"])):
            rows = [{k: float(x) if k not in ("ok","bad") else {"true":True,"false":False}[x]
                     for k,x in record.items()} for record in group]
            n = len(rows)
            if [x["k"] for x in rows] != list(range(1,n+1)) or any(
                    row[k] != rows[0][k] for row in rows for k in ("bath","h","step","ok","bad","theta","dt")):
                raise ValueError("Inconsistent stage rows")
            # Old is a column-major Float64 matrix with a rounding tail per direction.
            size = n*(n+1)//2
            raw = struct.unpack(f"={4*size}d",(folder/f"old-{key}.bin").read_bytes())
            yield key,rows,[math.fsum((a,b)) for a,b in zip(raw[:2*size],raw[2*size:],strict=True)]


def mean_height(a,b,R):
    # Average sqrt(R²-p²) in p². Factor the difference of cubes.
    u,v = math.sqrt((R-a)*(R+a)),math.sqrt((R-b)*(R+b))
    return (2/3)*(u+v-u*v/(u+v))


def chords(r, j, nodes):
    """Annulus j, impact parameter between r[j] and r[j+1]."""
    a,b = r[j:j+2]
    width2 = (b-a)*(b+a)
    area = math.pi*width2
    if nodes == 0:
        z = [0.] + [mean_height(a,b,R) for R in r[j+1:]]
        yield area,[right-left for left,right in zip(z,z[1:])]
    else:
        for m in range(nodes):
            x = (m+0.5)/nodes
            z = [0.] + [math.sqrt((R-b)*(R+b)+x*x*width2) for R in r[j+1:]]
            yield area*(2*x/nodes),[right-left for left,right in zip(z,z[1:])]


def integrate(rows, old, zone, nodes, *, incident=None, boundary=None, pressure=None, profile=None):
    """Optional boundary=(first exterior zone, gain) scales emerging
    intensities once. A mapping gives a gain for each exterior zone.
    Pressure weights use one mean per annulus."""
    gains = {} if boundary is None else dict([boundary]) if isinstance(boundary,tuple) else boundary
    if nodes and (pressure is not None or profile is not None):
        raise ValueError("Need annular means for pressure and fitted histories")
    n = len(rows)
    k = zone-1
    if not (0<=k<n and nodes>=0 and len(old)==n*(n+1)):
        raise ValueError("Invalid target, quadrature or history")
    r = [0.]+[s["r"] for s in rows]
    b = rows[k]["bath"]
    invh = 1/rows[k]["h"]
    a = [s["chi"]+invh for s in rows]
    V = rows[k]["V"]
    count = len(old)//2
    inner, outer, moments, stored = [],[],[],[]
    for j in range(k+1):
        first = j*n-j*(j-1)//2
        def source(i, offset):
            return b+(rows[i]["emit"]+old[first+i-j+offset]*invh)/a[i]
        for area,L in chords(r,j,nodes):
            I = b
            for direction,indices in ((0,range(n-1,j-1,-1)),(count,range(j,k+1))):
                for i in indices:
                    if direction and i+1 in gains and j<i:
                        I *= gains[i+1]
                    depth = a[i]*L[i-j]
                    frac = -math.expm1(-depth)
                    if profile is None:
                        S = source(i,direction)
                        intensity = S+(I-S)*(frac/depth)
                        exit_source = frac*S
                    else:
                        src = profile[first+i-j+direction]
                        intensity = I*(frac/depth)+src.mean
                        exit_source = src.exit
                    if i==k:
                        w = area*L[i-j]/V
                        moments.append(w*intensity)
                        if pressure is not None:
                            pressure.append(radial_weight(r,j,k)*intensity/V)
                        stored.append(w*old[first+i-j+direction])
                        if direction==0:
                            outer.append(-area*I)
                        elif j<k:
                            inner.append(area*I)
                            if incident is not None:
                                incident.append((area*I,math.exp(-depth)))
                    I = I*math.exp(-depth)+exit_source
                    if i==k:
                        if direction==0 and j<k:
                            inner.append(-area*I)
                        elif direction==count:
                            outer.append(area*I)
    left,right = math.fsum(inner),math.fsum(outer)
    J = math.fsum(moments)
    # Exact annulus volumes apply only at nodes=0. A finite set of
    # impact samples also changes the history and source volume weights.
    return left,right,J,math.fsum(stored)


def radial_weight(r,j,k):
    """Integral of mu^2 over one half annulus in shell k, in cm^3."""
    def outside(b,R):
        if R<=b:
            return 0.
        z = math.sqrt((R-b)*(R+b))
        return z**3/3-b*b*z+b**3*math.atan2(z,b)
    a,b = r[j:j+2]
    lo,hi = r[k:k+2]
    return (2*math.pi/3)*math.fsum([outside(a,hi),-outside(a,lo),
                                    -outside(b,hi),outside(b,lo)])


def power_limits(rows, old, zone, *, outer_area=False, profile=None):
    """Necessary bounds on net outer power/c with fixed net inner power/c.

    The first uses the production annuli, allowing arbitrary nonnegative
    illumination on both faces. The second uses continuous directions
    and the largest prescribed source over all incident directions.
    With outer_area, also bound r² by its outer value and integrate
    the exponential exactly. Retain the smaller of the two bounds.
    """
    n = len(rows)
    k = zone-1
    r = [0.]+[s["r"] for s in rows]
    x = rows[k-1] if k else {"lab_c":0.,"r":0.}
    y = rows[k]
    a = y["chi"]+1/y["h"]
    source = y["emit"]+a*y["bath"]
    inward,outward,transmit,q = [],[],[],[]
    for j in range(k+1):
        m = j*n-j*(j-1)//2+k-j
        # Only this shell is needed. Rebuilding every path at each
        # shell would make a full stage check cubic in mesh size.
        lo,hi = r[j:j+2]
        area = math.pi*((hi-lo)*(hi+lo))
        inner = mean_height(lo,hi,r[k]) if k>j else 0.
        depth = a*(mean_height(lo,hi,r[k+1])-inner)
        indices = m,m+len(old)//2
        if profile is None:
            qi,qo = (source+old[i]/y["h"] for i in indices)
            q.extend((qi,qo))
            weight = area*(-math.expm1(-depth))/a
        else:
            # Exact source contribution and extrema of the monotone
            # old profile for the continuous upper bound.
            qi,qo = (profile[i].exit for i in indices)
            for i in indices:
                q.extend((profile[i].minimum,profile[i].maximum))
            weight = area
        t = math.exp(-depth)
        outward.append(weight*qo)
        if j<k:
            inward.append(weight*qi)
            transmit.append(t)
        else:
            # A turning chord has two half paths and no inner boundary.
            outward.append(t*weight*qi)
    # Exterior illumination always subtracts at least as much outward
    # power as could be gained by its return through the inner face.
    Qout,Qin = math.fsum(outward),math.fsum(inward)
    maximum = max(transmit,default=0.)  # No inner face at the centre.
    native = Qout+maximum*(x["lab_c"]+Qin)

    # For w=exp(-a*(R-r)), d(w P/c)/dr <= 4πr² w qmax. Integrate
    # the secant upper bound of the convex w exactly over shell volume.
    width = y["r"]-x["r"]
    u = x["r"]/width
    phi = (.5*u*u+u/3+1/12)/(u*u+u+1/3)
    t = math.exp(-a*width)
    if min(q)<0:
        raise ValueError("Expected nonnegative effective sources")
    continuous = t*x["lab_c"]+y["V"]*max(q)*(1-(1-t)*phi)
    if outer_area:
        # The secant can overestimate the emitting volume by orders
        # of magnitude when the transport time length is short.
        volume = 4*math.pi*y["r"]**2*(-math.expm1(-a*width))/a
        continuous = min(continuous,t*x["lab_c"]+volume*max(q))
    return dict(source_in_c=Qin,source_out_c=Qout,max_transmission=maximum,
                native_limit_c=native,qmin=min(q),qmax=max(q),continuous_limit_c=continuous)


def report(rows, old, zone, nodes):
    incident = []
    left,right,J,previous = integrate(rows,old,zone,nodes,incident=incident)
    x,y = rows[zone-2:zone]
    capacity = y["V"]*(y["chi"]+1/y["h"])
    from_left = (x["lab_c"]-left)/capacity
    from_right = (right-y["lab_c"])/capacity
    mean = J+from_left+from_right
    # Frozen-coefficient diagnostic. Keep the inward hemisphere and the
    # shape of the outward hemisphere at the inner face. Scale only its
    # amplitude to deliver the measured net power there. The same rays
    # propagate this change to the outer face and into the volume mean.
    outgoing = math.fsum(p for p,_ in incident)
    if outgoing<=0 or min(p for p,_ in incident)<0:
        raise ValueError("Need nonnegative outgoing intensity and positive outgoing power")
    gain = 1+(x["lab_c"]-left)/outgoing
    transmission = math.fsum(p*t for p,t in incident)/outgoing
    propagated = right+(x["lab_c"]-left)*transmission
    boundary_mean = J+from_left*(1-transmission)
    # The transmission of any outward ray crossing the inner face
    # lies between the grazing and radial values. For nonnegative
    # angular intensity this also bounds every power-weighted average.
    # Tangent rays entirely inside the zone are part of the fixed term.
    required = outgoing+(x["lab_c"]-left)
    if required<0:
        raise ValueError("Net power would require negative outward illumination")
    a = y["chi"]+1/y["h"]
    width = y["r"]-x["r"]
    tmin = math.exp(-a*math.sqrt(width*(y["r"]+x["r"])))
    tmax = math.exp(-a*width)
    fixed = right-outgoing*transmission
    lower,upper = fixed+required*tmin,fixed+required*tmax
    return dict(id=int(y["id"]),zone=zone,nodes=nodes,ok=y["ok"],theta=y["theta"],
                dt=y["dt"],E=y["E"],J=J,previous_excess=previous,
                ray_in_c=left,ray_out_c=right,lab_in_c=x["lab_c"],lab_out_c=y["lab_c"],
                inner_shift=from_left,outer_shift=from_right,corrected=mean,
                tau_in=x["tau"],tau_out=y["tau"],wt_in=x["wt"],wt_out=y["wt"],
                gain=gain,transmission=transmission,propagated_c=propagated,boundary_mean=boundary_mean,
                incoming_c=outgoing-left,outgoing_c=outgoing,required_c=required,
                fixed_c=fixed,tmin=tmin,tmax=tmax,lower_c=lower,upper_c=upper,
                min_mean=J+from_left+(right-upper)/capacity,
                max_mean=J+from_left+(right-lower)/capacity,
                **power_limits(rows,old,zone))


if __name__=="__main__":
    folder,zone,subdivisions,*ids = sys.argv[1:]
    selected = set(map(int,ids))
    missing = selected.copy()
    writer = None
    for key,rows,old in stages(Path(folder)):
        if selected and key not in selected:
            continue
        for nodes in map(int,subdivisions.split(",")):
            row = report(rows,old,int(zone),nodes)
            if writer is None:
                writer = csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
        missing.discard(key)
    if writer is None or missing:
        raise ValueError("Missing stage data")
