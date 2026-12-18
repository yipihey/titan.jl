"""Measure enclosed deuterium from original abundances and both density words."""
from fractions import Fraction
from pathlib import Path
import subprocess
import sys

from cloud_centre import M_SUN
from cloud_common_time import clock
from cloud_prefix import pinned_provenance, recorded_span
from cloud_spectrum import check, checkpoint
from compare_cloud_forces import R_SUN
from compare_cloud_states import checkpoint_config, read, shell_volume
from compare_projection_window import records, save


def inventories(data):
    # Independent sums from full precision masses and differential gas
    # volumes. The explorer has only log mass, log XD and surface scalars.
    m,r = data["m"],data["r"]
    check(r[0]==m[0]==0,"Nonzero inner boundary")
    fuel = [Fraction(0)]
    integrated = [Fraction(0)]
    for i,y in enumerate(data["Y_nuc_2"]):
        x = 2*Fraction(y)
        gas = Fraction(m[i+1])-Fraction(m[i])
        density = Fraction(data["rho"][i])+Fraction(data["rho_lo"][i])
        check(0<x<=1 and gas>0 and density>0 and r[i+1]>r[i],"Invalid shell")
        fuel.append(fuel[-1]+x*gas)
        integrated.append(integrated[-1]+x*density*Fraction(shell_volume(r[i],r[i+1])))
    return fuel,integrated


def recover(source):
    pin = source/"pin"
    first,last = recorded_span(pin,1)
    pinned_provenance(source,pin/"prefix.sha256",range(first,last+1))
    prior = grid = None
    for n,row in zip(range(first,last+1),records(pin/"diagnostics.csv"),strict=True):
        header,stamp,data = read(checkpoint(source,n),precise=True)
        mesh = checkpoint_config(header)["mesh"]
        check(mesh["geometry"]=="spherical" and mesh["mode"]=="eulerian" and
              mesh["regular_centre"] and mesh["inner_mass"]==0,"Wrong geometry")
        check(stamp==clock(row) and float(row["step"])==n,"Unpaired history")
        if grid is None:
            grid = data["r"]
        check(data["r"]==grid,"Moving grid")
        if not int(float(row["has_protostar"])):
            prior = None
            continue
        j = int(float(row["j_surface"]))-1
        mass = data["m"][j]
        check(mass/M_SUN==float(row["M_surface"]) and grid[j]/R_SUN==float(row["R_surface"]),
              "Surface index mismatch")
        d,v = inventories(data)
        fixed = shift = change = ""
        if prior:
            old,p = prior
            face = max(j,old)
            delta = d[j]-p[old]
            common = d[face]-p[face]
            change,fixed,shift = (float(x/Fraction(M_SUN)) for x in (delta,common,delta-common))
        yield dict(step=n,j_surface=j+1,mass=float(d[j]/Fraction(M_SUN)),fraction=float(d[j]/mass),
                   volume_mass=float(v[j]/Fraction(M_SUN)),change=change,fixed=fixed,shift=shift,
                   T_max=max(data["T"]),L_D=float(row["L_D"]))
        prior = j,d


if __name__=="__main__":
    source,out = map(Path,sys.argv[1:3])
    save(out,recover(source))
    if len(sys.argv)>3:
        from explorer_step_slice import serve_slice
        with serve_slice(source) as (_,base,_,_):
            subprocess.run(["node",Path(__file__).with_name("explorer_deuterium.cjs"),
                            base,out,sys.argv[3]],check=True)
