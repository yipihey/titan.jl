"""Compare two pressure-gradient normalizations on archived cloud endpoints.

Usage: python3 -B scripts/cloud_width.py PILOT ACOUSTIC > widths.csv
The second directory contains the energy, pressure and parcel audits.
"""
import csv
import hashlib
import math
from pathlib import Path
import sys
import tomllib

from cloud_face import G, SIGMA
from compare_cloud_states import read, shell_volume


def lengths(lo, r, hi, inner, outer):
    """Cell centre spacing and dual mass / (face area × mean density), in cm."""
    if not (0 <= lo < r < hi and inner > 0 and outer > 0):
        raise ValueError("Expected two positive shells and an interior face")
    mass = inner*shell_volume(lo, r) + outer*shell_volume(r, hi)
    return (hi-lo)/2, mass/(4*math.pi*r*r*(inner+outer))


def binding_drop(lo, r, hi, inner, outer, enclosed):
    """Self-gravity force / area from v1 gvar_in and gvar_out.

    Use physical cgs gas mass here. V1 stores mass divided by 4π.
    The halo is excluded and treated separately at the node.
    """
    def side(a, b, rho, below):
        offset = enclosed/(4*math.pi) - rho*r**3/3
        if below:  # upper endpoint of the inner shell
            factor = (b+2*a)/(2*b)
            poly = 2*b**3+4*b*b*a+6*b*a*a+3*a**3
        else:      # lower endpoint of the outer shell
            factor = (2*b+a)/(2*a)
            poly = 3*b**3+6*b*b*a+4*b*a*a+2*a**3
        return rho*(b-a)*(offset*factor+rho*poly/30)/(b*b+a*b+a*a)
    return 4*math.pi*G*(side(lo,r,inner,True)+side(r,hi,outer,False))


def archive(path):
    with path.open() as stream:
        rows = csv.DictReader(stream)
        for step in range(310, 378):
            # Consume exactly six rows in each block. The two-sided
            # calculation uses only the five faces between these shells.
            block = [next(rows) for _ in range(6)]
            if [(int(r["step"]), int(r["zone"])) for r in block] != [(step,k) for k in range(1,7)]:
                raise ValueError(f"Misaligned rows in {path} at step {step}")
            yield [{k:float(v) for k,v in r.items() if v and v!="missing"} for r in block]
        if next(rows, None) is not None:
            raise ValueError(f"Extra rows in {path}")


def report(root, here):
    hashes = dict(reversed(line.split()) for line in (here/"../../../prefix.sha256").read_text().splitlines())
    checkpoint = "ck/ck_000000310.h5"
    for f in (checkpoint, "boundary.toml", "config.toml"):
        if hashlib.sha256((root/f).read_bytes()).hexdigest() != hashes[f]:
            raise ValueError(f"Changed pilot input {f}")
    _, _, state = read(root/checkpoint)
    rad = state["r"]
    cfg = tomllib.loads((root/"config.toml").read_text())
    alpha = cfg["convection"]["alpha_mlt"]
    halo = tomllib.loads((root/"boundary.toml").read_text())["ext_halo"]
    if rad[0] != 0 or rad[6] > halo["r_tab"][0] or cfg["hydro"]["gravity"] != "newtonian":
        raise ValueError("Expected Newtonian cloud inside the constant-density halo core")
    files = ("energy", "pressure", "balance", "adiabat")
    for cells, pressure, balance, thermo in zip(*(archive(here/(f+".csv")) for f in files), strict=True):
        for k, c in enumerate(cells):
            if c["mass_g"] != c["rho"]*shell_volume(rad[k],rad[k+1]):
                raise ValueError("Inconsistent mass or changing grid")
        for j in range(1,6):
            a, b = cells[j-1:j+1]
            p, t = pressure[j-1], balance[j-1]
            r = rad[j]
            dr, dm = lengths(*rad[j-1:j+2], a["rho"], b["rho"])
            mass = math.fsum(c["mass_g"] for c in cells[:j])
            halo_mass = halo["rho_tab"][0]*shell_volume(0,r)
            g = G*(mass + halo_mass)/r**2
            rho, w, T, cp, kap = (t[k] for k in ("rho","speed","T","cp","kap"))
            pl, pr = p["gas_lo"]+p["eq_lo"], p["gas_hi"]+p["eq_hi"]
            gamma = (thermo[j-1]["gamma"]+thermo[j]["gamma"])/2
            if not (rho == (a["rho"]+b["rho"])/2 and T == (a["T_K"]+b["T_K"])/2 and
                    w == a["w_outer"] and t["flux"] == p["flux_eq"] == thermo[j-1]["flux"]):
                raise ValueError("Inconsistent face states")
            h = (pl+pr)/(2*rho*g)
            ell = t["ell"]
            old_ell = alpha*r/math.hypot(1,r/h)
            # Infer the common expansion coefficient from the archived velocity scale.
            delta = 8*t["a"]**2*p["H_eq"]/(g*ell**2)
            contrast = math.log(b["rho"]/a["rho"]) - math.log(pr/pl)/gamma
            def terms(length, width):
                drive = rho*cp*T*w*length*contrast/(2*delta*width)
                loss = 32*SIGMA*rho*T**4*kap*w*w/(g*delta*(1+(kap*rho*length)**2/3))
                return drive, loss
            drive, loss = terms(ell, dr)
            alt, _ = terms(ell, dm)
            old_drive, old_loss = terms(old_ell, dm)
            residual = math.fsum((drive, -loss, -t["flux"]))
            scale = abs(drive)+abs(loss)
            # Use the momentum pressures here, including turbulent pressure.
            # Equilibrium radiation pressure above belongs only to the parcel.
            drop = a["pressure"]-b["pressure"]
            spacing = max(math.ulp(c["pressure"]) for c in (a,b))
            support = g*rho*dm
            # V1 used the same node weight for external gravity under GVAR.
            binding = binding_drop(*rad[j-1:j+2],a["rho"],b["rho"],mass)
            external = G*halo_mass/r**2*rho*dm
            radial = g*(a["rho"]*(r-rad[j-1])+b["rho"]*(rad[j+1]-r))/2
            result = dict(step=int(a["step"]), zone=j, r_cm=r, g=g, dr_cm=dr, dm_cm=dm,
                          dm_over_dr=dm/dr, r_over_H=r/h, length_ratio=old_ell/ell,
                          gravity_drop=support, gravity_ulps=support/spacing,
                          gfv_ratio=radial/support, gvar_ratio=(binding+external)/support,
                          pressure_drop=drop, pressure_acc=drop/(rho*dm),
                          drive=drive, loss=loss, flux=t["flux"], gap=residual/scale,
                          flux_mass_width=alt-loss, flux_v1_geometry=old_drive-old_loss)
            if not all(map(math.isfinite,result.values())):
                raise ValueError("Incomplete face comparison")
            yield result


if __name__ == "__main__":
    data = list(report(*map(Path,sys.argv[1:])))
    out = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    out.writeheader()
    out.writerows(data)
