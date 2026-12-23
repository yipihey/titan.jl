"""Decompose the signed compatible gravity power in the dense graded cloud."""
from itertools import groupby, pairwise
from math import fsum, pi
from pathlib import Path
import sys
import tomllib

from compare_cloud_forces import R_SUN
from compare_line_profiles import write_table
from force_window import G
from graded_force_rate import flux
from graded_ledger import read
from graded_timestep import read as records
from graded_viscosity import MASS_EDGES, M_SUN, compare, profiles, project


def split(r,m,u,mdot,halo_density):
    """Specific powers shared equally per gram between the two adjoining shells."""
    l,x,b = r
    left,inside,right = m
    dual = (right-left)/2
    g = G*(inside/x**2 + 4*pi/3*halo_density*x)
    # Difference the gas inverse radii and integrate the constant halo core exactly.
    jump = G*((left*(1/l-1/x)+right*(1/x-1/b))/2 + pi/3*halo_density*(b*b-l*l))
    length = (b-l)/2
    volume_over_area = (b**3-l**3)/(6*x*x)
    return dict(density=(dual*u-mdot*volume_over_area)*g/(2*dual),
                geometry=mdot*(volume_over_area-length)*g/(2*dual),
                potential=mdot*(g*length-jump)/(2*dual),
                momentum=-u*g/2)


def shells(z,rows,halo):
    r = [0.]+[s["r"]*R_SUN for s in z]
    m = [0.]+[s["m"]*M_SUN for s in z]
    u = [0.]+[s["u"] for s in z]
    rho = [s["rho"] for s in z]
    lo,hi = int(rows[0]["k"])-1,int(rows[-1]["k"])
    if r[hi+1]>halo["r_tab"][0]:
        raise ValueError("Outside the constant density halo core")
    faces = []
    for j in range(lo,hi+1):
        def evaluate(rate):
            return split(r[j-1:j+2],m[j-1:j+2],u[j],rate,halo["rho_tab"][0])
        native = evaluate(flux(r,u,rho,j))
        # Offline comparison only. Interpolate between adjacent radial midpoints.
        w = (r[j]-r[j-1])/(r[j+1]-r[j-1])
        centered = evaluate(4*pi*r[j]**2*u[j]*((1-w)*rho[j-1]+w*rho[j]))
        native["centered"] = fsum(centered[k] for k in ("density","geometry","potential"))
        faces.append(native)
    terms = {key:[(a[key]+b[key])*float(row["mass"])
                  for (a,b),row in zip(pairwise(faces),rows,strict=True)] for key in faces[0]}
    terms["native"] = [float(row["gravity_work"]) for row in rows]
    errors = [abs(a+b+c-d) for a,b,c,d in zip(*(terms[k] for k in
              ("density","geometry","potential","native")))]
    return [s["m"] for s in z[lo-1:hi]],terms,fsum(errors)/fsum(map(abs,terms["native"]))


def history(zones,rates,halo,n,radius):
    samples = profiles(zones,rates,n,radius)["all"]
    zone_steps = groupby(read(zones),lambda s:int(s["step"]))
    rate_steps = groupby(records(rates),lambda s:int(s["step"]))
    for s,(i,z),(j,rows) in zip(samples,zone_steps,rate_steps,strict=True):
        if i!=s.step or j!=s.step:
            raise ValueError("Step mismatch")
        edges,terms,error = shells(list(z),list(rows),halo)
        powers = {k:fsum(v) for k,v in terms.items()}
        for k,v in terms.items():
            powers["mass_"+k] = fsum(project(edges,v,MASS_EDGES[2:],False))
        yield s._replace(rates=powers,gas=None,error=error)


if __name__=="__main__":
    zones,rates,boundary = map(Path,sys.argv[1:])
    halo = tomllib.loads(boundary.read_text())["ext_halo"]
    radius = read(zones/"101/zones.csv")[0]["r"]
    result = []
    for name,n in (("101",1),("137",2),("209",4)):
        data = list(history(zones/name/"zones.csv",rates/name/"rates.csv",halo,n,radius))
        for row in compare(data):
            result.append(dict(nz=name,max_relative_error=max(s.error for s in data),**row))
    write_table(sys.stdout,result)
