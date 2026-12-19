"""Compare fixed-state gas gravity work with independent energy derivatives."""
import csv
import math
from pathlib import Path
import sys
import tomllib

from check_cloud_width import G, archive, energy_derivative
from check_cloud_jump import read


def audit(run,geometry,trial):
    node = read(geometry/"jump/after.csv")
    shell = read(trial)
    widths = read(geometry/"widths.csv")
    halo = tomllib.loads((run/"boundary.toml").read_text())["ext_halo"]
    beta = 2*math.pi*G*halo["rho_tab"][0]/3
    gerr, qerr = [], []
    for i,cells in enumerate(archive(geometry/"../energy.csv")):
        volume = 0.
        radii = [0.]
        for c in cells:
            volume += c["mass_g"]/c["rho"]
            radii.append(math.cbrt(3*volume/(4*math.pi)))
        assert radii[-1] < halo["r_tab"][0]
        for j in range(1,6):
            k = i*5+j-1
            a,b = cells[j-1:j+1]
            t,n = shell[k],node[k]
            assert t["mdot"] == n["mdot"]
            lo,x,hi = radii[j-1:j+2]
            args = lo,x,hi,a["rho"],b["rho"],t["mass"]
            area_mass = 8*math.pi*x*x/(a["mass_g"]+b["mass_g"])
            g = area_mass*energy_derivative(*args) + 2*beta*x
            q = energy_derivative(*args,transfer=True) + beta*(hi**2-lo**2)/2
            gerr.append(abs(t["g"]/g-1))
            qerr.append(abs(t["jump"]/q-1))
            # Compare with v1 GVAR, reconstructed from shell masses instead
            # of the separate enclosed-mass unknown. Report the discrepancy.
            t["gvar_error"] = abs(t["g"]/(widths[k]["g"]*widths[k]["gvar_ratio"])-1)
    # Same geometry reconstruction and arithmetic allowance as the width audit.
    print("force",max(gerr),"transfer",max(qerr),"v1 force",max(t["gvar_error"] for t in shell))
    assert max(gerr+qerr) <= 64*sys.float_info.epsilon
    for j in range(1,6):
        old,new = node[j-1::5],shell[j-1::5]
        def total(data,field):
            return math.fsum(abs(r[field]) for r in data)
        def imbalance(data):
            return total(data,"gap")/(total(data,"adv")+total(data,"work"))
        print("face",j,"absolute work gap / gross, node and shell",imbalance(old),imbalance(new))
        print("absolute heat sums, node, force only and shell",
              total(old,"heat"),total(new,"force_only"),total(new,"heat"))
        print("smaller, sign changes",sum(abs(t["heat"])<abs(n["heat"]) for n,t in zip(old,new)),
              sum(t["heat"]*n["heat"]<0 for n,t in zip(old,new)))


if __name__ == "__main__":
    audit(*map(Path,sys.argv[1:]))
