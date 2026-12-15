"""Reintegrate a distributed IR stage with subdivided impact annuli.

Use the coarse history unchanged on each subdivision. Recompute outward
gains from the recorded lab powers. No dependence on a fitted closure
or a new pressure-work term from the refined rays is included.
"""
import csv
import math
from pathlib import Path
import sys

from cloud_ir_chords import mean_height, stages


def angular_volume(a,b,lo,hi):
    """Integral of μ² over a half chord bundle, in cm³.

    Subtract the cap primitives at a and b algebraically. For a narrow
    central beam and a remote shell, subtracting two O(R³) terms loses
    even the leading digits of the pressure carried from the core.
    """
    def cap(R):
        if R<=a:
            return 0.
        u = math.sqrt((R-a)*(R+a))
        v = math.sqrt((R-b)*(R+b))
        if u<a/2:
            # Near tangency integrate z⁴/(p²+z²) by its alternating
            # series. Each successive term is less than a quarter
            # of the previous one. Stop when it no longer changes F.
            def tangent(p,z):
                q = (z/p)**2
                term = z**3*q
                total = 0.
                k = 5
                while total+term/k!=total:
                    total += term/k
                    term *= -q
                    k += 2
                return total
            return tangent(a,u)-tangent(b,v)
        width = (b-a)*(a+b)
        dz = width/(u+v)
        angle = math.atan2(b*dz+(b-a)*v,u*v+a*b)
        return math.fsum([dz*((u*u+u*v+v*v)/3-a*a),width*v,
                          (a-b)*(a*a+a*b+b*b)*math.atan2(v,b),a**3*angle])
    return (2*math.pi/3)*(cap(hi)-cap(lo))


def geometry(r,parts,last):
    # Uniform spacing in tangent height. Each subannulus has the exact
    # projected area and the volume-averaged length of its own chord.
    if not 1<=last<len(r) or parts<=0:
        raise ValueError("Invalid outer shell or subdivision count")
    grid = []
    for j in range(last):
        lo,hi = r[j:j+2]
        width2 = (hi-lo)*(hi+lo)
        for m in range(parts):
            a = lo if m==0 else b
            t = (parts-m-1)/parts
            b = hi if m+1==parts else math.sqrt(lo*lo+(1-t)*(1+t)*width2)
            area = math.pi*((b-a)*(b+a))
            height = [0.]+[mean_height(a,b,R) for R in r[j+1:]]
            if not a<b or not all(x<y for x,y in zip(height,height[1:])):
                raise ValueError("Unresolved angular subdivision")
            L = [y-x for x,y in zip(height,height[1:])]
            pressure = [angular_volume(a,b,r[k],r[k+1]) for k in range(j,last)]
            grid.append((j,area,L,pressure))
    return grid


def resolve(data,old,grid,parts,last):
    n = len(data)
    half = n*(n+1)//2
    if len(old)!=2*half or len(grid)!=parts*last:
        raise ValueError("Wrong incident field or geometry")
    bath = data[0]["bath"]
    invh = 1/data[0]["h"]
    a = [r["chi"]+invh for r in data]
    def source(i,p):
        return bath+(data[i]["emit"]+old[p]*invh)/a[i]

    # Incoming from the exterior. No matching acts on these directions.
    inward = [[] for _ in range(last)]
    beam = []
    for j,A,L,K in grid:
        first = j*n-j*(j-1)//2
        I = bath
        for i in range(n-1,j-1,-1):
            S = source(i,first+i-j)
            d = a[i]*L[i-j]
            weight = -math.expm1(-d)
            if i<last:
                M = S+(I-S)*(weight/d)
                inward[i].append((A*I,A*L[i-j]*M,K[i-j]*M))
            I = math.exp(-d)*I+weight*S
        beam.append(I)

    inner_power = 0.
    for i in range(last):
        row = data[i]
        energy,pressure,exits = [],[],[]
        count = parts*(i+1)
        for u in range(count):
            j,A,L,K = grid[u]
            p = i-j
            S = source(i,half+j*n-j*(j-1)//2+p)
            d = a[i]*L[p]
            weight = -math.expm1(-d)
            I = beam[u]
            M = S+(I-S)*(weight/d)
            beam[u] = math.exp(-d)*I+weight*S
            exits.append(A*beam[u])
            energy.append(A*L[p]*M)
            pressure.append(K[p]*M)
        pin,e,k = zip(*inward[i],strict=True)
        J = (math.fsum(e)+math.fsum(energy))/row["V"]
        f = (math.fsum(k)+math.fsum(pressure))/(J*row["V"])
        outward = math.fsum(exits)
        P = outward-math.fsum(pin)
        delta = P-row["lab_c"]
        shift = (delta-inner_power)/row["V"]/a[i]
        if i+1<n:
            increment = -(1-row["wt"])*delta
            gain = 1+increment/outward
            for u in range(count):
                beam[u] *= gain
        else:
            increment,gain = 0.,1.
        if not all(math.isfinite(v) for v in (J,shift,P,f,gain)) or min(beam[:count])<0 or gain<0:
            raise ValueError("Negative illumination")
        bound = 4*math.pi*row["r"]**2*J
        if parts==1:
            # Independent total-intensity computation, including the
            # bath, with geometry obtained by differencing heights.
            discrepancies = [abs(J-row["J"])/J,abs(f-row["f"]),
                             abs(P-row["ray_c"])/bound,abs(shift-row["shift"])/J]
            if i+1<n:
                discrepancies.append(abs(increment-data[i+1]["increment"])/bound)
            if max(discrepancies)>1.e-12:
                raise ValueError((row["id"],i+1,discrepancies))
        yield dict(id=int(row["id"]),step=int(row["step"]),parts=parts,shell=i+1,
                   f=f,df=f-row["f"],J=J,dJ=J/row["J"]-1,
                   shift=shift,mean_change=((J-row["J"])+(shift-row["shift"]))/row["J"],
                   ray_c=P,delta_c=P-row["ray_c"],scaled_flux=(P-row["ray_c"])/bound,
                   gain=gain)
        inner_power = delta+increment


def audit(folder,first,last,parts,ids):
    grid = None
    pending = set(ids)
    for idx,data,old in stages(folder):
        if ids and idx not in pending:
            continue
        pending.discard(idx)
        radii = [0.]+[row["r"] for row in data]
        if grid is None:
            r = radii
            grid = {n:geometry(r,n,last) for n in parts}
        if radii!=r or not 1<=first<=last or "gain" not in data[0]:
            raise ValueError("Expected a distributed replay on a fixed sphere")
        for n,geom in grid.items():
            for rec in resolve(data,old,geom,n,last):
                if rec["shell"]>=first:
                    yield rec
    if pending:
        raise ValueError("Incomplete stage list")


def maxima(records):
    """Compare all shells to the finest angular discretization.
    Use the finest J in both flux scales to avoid a moving denominator.
    """
    groups = {}
    for r in records:
        group = groups.setdefault((r["id"],r["shell"]),{})
        if r["parts"] in group:
            raise ValueError("Repeated resolution")
        group[r["parts"]] = r
    if not groups:
        raise ValueError("Missing angular audit")
    levels = sorted(next(iter(groups.values())))
    if len(levels)<2 or any(sorted(g)!=levels for g in groups.values()):
        raise ValueError("Incomplete refinement")
    for parts in levels[:-1]:
        for field in ("f","J","flux","mean_change"):
            def error(g):
                a,b = g[parts],g[levels[-1]]
                if field=="J":
                    return abs(a["J"]/b["J"]-1)
                if field=="flux":
                    return abs(a["scaled_flux"]*a["J"]/b["J"]-b["scaled_flux"])
                return abs(a[field]-b[field])
            where = max(groups,key=lambda key:error(groups[key]))
            yield dict(parts=parts,reference=levels[-1],field=field,
                       comparisons=len(groups),peak=error(groups[where]),id=where[0],shell=where[1])


if __name__=="__main__":
    summary = sys.argv[1]=="--summary"
    if summary:
        sys.argv.pop(1)
    folder,first,last,parts,*ids = sys.argv[1:]
    writer = None
    records = audit(Path(folder),int(first),int(last),list(map(int,parts.split(","))),list(map(int,ids)))
    for row in maxima(records) if summary else records:
        if writer is None:
            writer = csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
    if writer is None:
        raise ValueError("Empty trace")
