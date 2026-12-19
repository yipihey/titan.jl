"""Face velocity changes from impulses at matching enclosed-mass crossings."""
from itertools import pairwise
from math import fsum, isfinite, pi
from pathlib import Path
from struct import pack
import sys
import tomllib
from typing import NamedTuple

from aperture_history import crossing, elapsed, series
from cloud_impulse import increments, sample
from cloud_prefix import performance_clock, pinned_provenance
from cloud_spectrum import check
from cloud_viscosity import tensor_stress
from compare_cloud_forces import R_SUN
from compare_cloud_states import checkpoint_frames, read, shell_volume
from compare_projection_window import save
from force_window import TERMS


class Point(NamedTuple):
    mass: float
    u: float
    force: dict
    shared_mass: float
    shared_viscous_force: float


def viscous_face(h,state,j,stride):
    """Quadratic stress on a dual volume, optionally grouping adjacent shells."""
    r,u,rho = state["r"],state["u"],state["rho"]
    check(h["cq1"]==0 and not h["hydrostatic"] and 0<stride<=j and j+stride<len(r),
          "Need pure quadratic stress on an interior face")
    def cell(left,right):
        mass = fsum(rho[i]*shell_volume(r[i],r[i+1]) for i in range(left,right))
        density = rho[left] if stride==1 else mass/shell_volume(r[left],r[right])
        stress,_ = tensor_stress(h,r[left],r[right],u[left],u[right],density,0.)
        return mass,4*pi*((r[left]+r[right])/2)**3*stress
    m0,q0 = cell(j-stride,j)
    m1,q1 = cell(j,j+stride)
    return (m0+m1)/2,(q0-q1)/r[j]


def velocity_terms(m0,u0,m1,u1,impulse):
    """Use Δ(Mu) = mean(M) Δu + mean(u) ΔM over a single interval."""
    check(min(m0,m1)>0 and all(map(isfinite,(m0,u0,m1,u1,*impulse.values()))),
          "Invalid face state or impulse")
    mean = (m0+m1)/2
    forces = {k:v/mean for k,v in impulse.items()}
    mass = -((u0+u1)/2)*(m1-m0)/mean
    return dict(**forces,mass=mass,change=u1-u0,gap=fsum((u1,-u0,-mass,-forces["net"])))


def interpolate(left,right,f):
    check(0<=f<=1,"Interpolation outside sample")
    def mix(a,b):
        return (1-f)*a+f*b
    return Point(mix(left.mass,right.mass),mix(left.u,right.u),
                 {k:mix(left.force[k],right.force[k]) for k in TERMS},
                 mix(left.shared_mass,right.shared_mass),
                 mix(left.shared_viscous_force,right.shared_viscous_force))


def samples(root,pin,seq,first,last,faces,reference):
    pinned_provenance(root,pin,range(first,last+1))
    h = tomllib.loads((root/"config.toml").read_text())["hydro"]
    lookup = {int(group[faces[0]]["step"]):group for group in seq}
    out = {}
    for frame,s,state in checkpoint_frames(root,first,last):
        i = int(s["step"])
        row = lookup[i]
        check(performance_clock(s)==(row[faces[0]]["time_s"],row[faces[0]]["time_lo_s"]),
              "Different sample clock")
        out[i] = {}
        for k in faces:
            r = row[k]
            j = int(r["native"])
            value = sample(state,frame,j)
            check((value[1],state["r"][j]/R_SUN)==(r["u_outer_cm_s"],r["r_Rsun"]),
                  "Mismatched face state")
            stride = j//k
            check(stride in (1,2) and j==stride*k and
                  state["r"][j-stride:j+stride+1:stride]==reference[k-1:k+2],
                  "Not a common radial stencil")
            m,v = viscous_face(h,state,j,1)
            acc = frame["mom_viscosity"][j-1]
            check(m==value[0] and (pack("<f",v/m)==pack("<f",acc) or v==acc==0),
                  "Invalid native tensor stress")
            out[i][k] = Point(*value,*viscous_face(h,state,j,stride))
    return out


def clipped(data,face,start,stop):
    """Clip endpoint quadrature at the two interpolated crossing times."""
    a,b,f = start
    c,d,g = stop
    i,j = int(a["step"]),int(c["step"])
    check(j>i,"Overlapping brackets")
    states = [interpolate(data[i][face],data[i+1][face],f)]
    for k in range(i+1,j+1):
        states.append(data[k][face])
    states.append(interpolate(data[j][face],data[j+1][face],g))
    return states


def interval(data,clock,face,start,stop):
    a,b,f = start
    c,d,g = stop
    i,j = int(a["step"]),int(c["step"])
    points = clipped(data,face,start,stop)
    durations = [(1-f)*elapsed(a,b)]
    durations.extend(elapsed(clock[t],clock[t+1]) for t in range(i+1,j))
    durations.append(g*elapsed(c,d))
    # Endpoint events may add an exact zero interval.
    terms = []
    for (x,y),dt in zip(pairwise(points),durations,strict=True):
        if dt==0:
            check(x==y,"Motion in zero time")
            continue
        parts = velocity_terms(x.mass,x.u,y.mass,y.u,increments(x.force,y.force,dt))
        parts["shared_viscosity"] = dt*(x.shared_viscous_force+y.shared_viscous_force)/(x.shared_mass+y.shared_mass)
        terms.append(parts)
    return dict(u0=points[0].u,u1=points[-1].u,duration=fsum(durations),
                **{key:fsum(row[key] for row in terms) for key in terms[0]},
                absolute_gap=fsum(abs(r["gap"]) for r in terms))


def compare(root,native,name,anchor,faces,targets,reference):
    seq = series(native/(name+".csv"))
    clock = {int(row[anchor]["step"]):row[anchor] for row in seq}
    bounds = [crossing(seq,anchor,m)[0] for m in targets]
    first,last = int(bounds[0][0]["step"]),int(bounds[-1][1]["step"])
    data = samples(root,native/name/"prefix.sha256",seq,first,last,faces,reference)
    for (m0,m1),(start,stop) in zip(pairwise(targets),pairwise(bounds),strict=True):
        for k in faces:
            yield dict(grid=name,anchor=anchor,m0=m0,m1=m1,face=k,r_Rsun=seq[0][k]["r_Rsun"],
                       **interval(data,clock,k,start,stop))


if __name__=="__main__":
    base,fine,native,out = map(Path,sys.argv[1:5])
    anchor = int(sys.argv[5])
    faces = list(map(int,sys.argv[6].split(",")))
    targets = list(map(float,sys.argv[7:]))
    check(faces and sorted(set(faces))==faces and len(targets)>1 and
          sorted(set(targets))==targets,"Invalid faces or targets")
    reference = read(base/"ck"/"ck_000000000.h5")[2]["r"]
    save(out,(r for root,name in ((base,"base"),(fine,"fine"))
              for r in compare(root,native,name,anchor,faces,targets,reference)))
