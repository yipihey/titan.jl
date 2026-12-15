"""Sensitivity of emergent IR directions to a source gradient at fixed power.

Use after the full stage and history audit of a distributed replay.
This does not solve the inner region or modify the accepted state.
"""
import csv
import math
from pathlib import Path
import sys

from cloud_ir_chords import chords, integrate, radial_weight, stages


def mean_square(x,y):
    """Volume average of r² in [x,y]."""
    return .6*(y**5-x**5)/(y**3-x**3)


def response(z,L,a,offset):
    """Integral of a exp(-as) [offset-2 z s+s²] from 0 to L."""
    d = a*L
    e = math.exp(-d)
    m0 = -math.expm1(-d)
    if d>=1:
        m1 = m0/d-e
        m2 = 2*m1/d-e
    else:
        # Integrate the Taylor series for exp(-d u). At d<1 the
        # first omitted coefficient is smaller than 1/19!.
        term = d
        m1,m2 = d/2,d/3
        for k in range(1,19):
            term *= -d/k
            m1 += term/(k+2)
            m2 += term/(k+3)
    return offset*m0 + L*(L*m2-2*z*m1)


def gradient_ray(lo,hi,inner,a,nodes):
    # Projected area is uniform in squared impact parameter. Integrate
    # in tangent height to regularize both grazing endpoints. A turning
    # ray traverses the same shell again after closest approach.
    offset = 1-mean_square(inner,1.)
    def point(u):
        z2 = u*u*(hi-lo)*(hi+lo)
        z = math.sqrt((1-hi)*(1+hi)+z2)
        if lo==inner:
            L = 2*z
        else:
            b = math.sqrt((inner-hi)*(inner+hi)+z2)
            L = (1-inner)*(1+inner)/(z+b)
        return 2*u*response(z,L,a,offset)
    return math.fsum(point((i+.5)/nodes) for i in range(nodes))/nodes


def probe(data,old,nodes):
    # Last pure moment face. k indexes its inner shell, counting from one.
    k = max(i+1 for i,row in enumerate(data[:-1]) if row["wt"]==0)
    if not 2<=k<len(data):
        raise ValueError("No usable moment interface")
    prior,x,y = data[k-2:k+1]
    R = x["r"]
    r = [0.]+[q["r"] for q in data]
    inner = prior["r"]/R
    a = x["chi"]+1/x["h"]
    def isotropic(q):
        return q["bath"]+q["emit"]/(q["chi"]+1/q["h"])
    S = isotropic(x)
    mean = mean_square(inner,1.)
    extrapolated = S+(1-mean)*(S-isotropic(prior))/(mean-mean_square(r[k-2]/R,inner))
    gain = y["gain"]
    incident = []
    earlier = {j+1:data[j]["gain"] for j in range(1,k)}
    net,_,_,_ = integrate(data,old,k+1,0,incident=incident,boundary=earlier)
    outgoing = math.fsum(p for p,_ in incident)
    if len(incident)!=k or abs(net+(gain-1)*outgoing-x["lab_c"])>1.e-12*outgoing:
        raise ValueError("Unexpected interface illumination")
    areas,ray,weights = [],[],[]
    for j in range(k):
        (area,lengths), = chords(r,j,0)
        areas.append(area)
        ray.append(gradient_ray(r[j]/R,r[j+1]/R,inner,a*R,nodes))
        L = lengths[k-j]
        depth = L*(y["chi"]+1/y["h"])
        m = -math.expm1(-depth)/depth
        weights.append((area*L*m,radial_weight(r,j,k)*m))
    slope = (gain-1)*outgoing/math.fsum(A*v for A,v in zip(areas,ray,strict=True))
    edge = S+(1-mean)*slope
    base = S+(inner**2-mean)*slope
    change = []
    new = []
    for A,v,(p,_) in zip(areas,ray,incident,strict=True):
        new.append(p/A+slope*v)
        change.append(new[-1]-gain*p/A)
    mismatch = math.fsum(A*d for A,d in zip(areas,change,strict=True))
    if abs(mismatch)>1.e-12*outgoing:
        raise ValueError("Power was not held fixed")
    deltaJ,deltaK = [math.fsum(w[i]*d for w,d in zip(weights,change,strict=True))/y["V"]
                     for i in range(2)]
    deltaP = math.fsum(A*d*t for A,d,(_,t) in zip(areas,change,incident,strict=True))
    if abs(deltaP+y["V"]*(y["chi"]+1/y["h"])*deltaJ)>1.e-12*outgoing:
        raise ValueError("Nonconservative exterior response")
    f = (y["J"]*y["f"]+deltaK)/(y["J"]+deltaJ)
    return dict(id=int(x["id"]),step=int(x["step"]),nodes=nodes,zone=k,depth=a*R*(1-inner),
                source=S,extrapolated=extrapolated,edge=edge,base=base,minimum=min(new),
                gain=gain,relative_shift=deltaJ/y["J"],factor=y["f"],delta_factor=f-y["f"],
                power_delta_c=deltaP,power_c=y["ray_c"],closure=mismatch/outgoing)


if __name__=="__main__":
    folder,*levels = sys.argv[1:]
    levels = list(map(int,levels))
    if not levels or min(levels)<1:
        raise ValueError("Supply positive angular subdivisions")
    writer = None
    for i,data,old in stages(Path(folder)):
        for n in levels:
            record = probe(data,old,n)
            if writer is None:
                writer = csv.DictWriter(sys.stdout,fieldnames=record,lineterminator="\n")
                writer.writeheader()
            writer.writerow(record)
    if writer is None:
        raise ValueError("No stages")
