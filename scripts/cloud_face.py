"""Reduce the first two zones of a cloud_parcels.jl replay at a regular centre.

python3 -B scripts/cloud_face.py RUN REPLAY > face.csv
Flux terms are outward positive. Local velocity tendencies are in cm/s².
"""
import csv
import math
from pathlib import Path
import sys
import tomllib

from compare_cloud_states import checkpoint_config, read, shell_volume

G = 6.67430e-8
SIGMA = 5.670374419e-5
A_RAD = 4*SIGMA/2.99792458e10


def split_face(a,b,p,alpha,halo_density):
    """Use τ instead of opacity and reconstruct the two competing fluxes."""
    r, w, tau = a["r_outer_cm"], a["w"], a["tau_blob"]
    def mean(name):
        return (a[name]+b[name])/2
    rho, T, cp, delta = map(mean, ("rho","T_K","cp","delta"))
    if not (0 <= w < math.inf and 0 <= tau < math.inf and 0 <= halo_density < math.inf and
            all(0 < v < math.inf for v in (r,rho,T,cp,delta,alpha,a["dm_g"]))):
        raise ValueError("Invalid central convection inputs")
    # The regular first cell and constant-density halo core fill the same sphere.
    g = G*(a["dm_g"]+halo_density*shell_volume(0,r))/r**2
    P = mean("p_gas") + A_RAD*(a["T_K"]**4+b["T_K"]**4)/6
    hp = 1/(1/r + rho*g/P)
    ell = alpha*hp
    speed2 = alpha**2 * g*delta*hp/8
    loss_per_w = 8*SIGMA*T**3*tau/(rho*cp*speed2*(1+tau**2/3))
    sup = a["sup"]
    factor = rho*cp*T*alpha/2
    driven = factor*w*sup
    loss = factor*w*w*loss_per_w
    scale = abs(driven)+abs(loss)
    # Vary w alone, keeping all face coefficients fixed.
    # The zero other than w=0 exists only for positive driving and loss.
    zero = sup/loss_per_w if sup>0 and loss_per_w>0 else None
    source = speed2*(sup-w*loss_per_w)/ell
    drag = -w*w/ell
    power = -4*math.pi*r*r*a["F_conv"]
    terms = dict(g_cm_s2=g,pressure_ratio=b["p_gas"]/a["p_gas"],
                 T_outer_over_inner=b["T_K"]/a["T_K"],speed2=speed2,
                 drive_flux=driven,loss_flux=-loss,net_flux=a["F_conv"],
                 flux_gap_over_gross=math.fsum((driven,-loss,-a["F_conv"]))/scale if scale else None,
                 heat_gap=power/a["dm_g"]-a["conv_erg_g_s"],
                 w_cm_s=w,zero_flux_w=zero,delta_w_cm_s=zero-w if zero is not None else None,
                 loss_gap=w*loss_per_w-a["loss"],buoyancy=source,drag=drag,
                 local_gap=math.fsum((source,drag,-p["local_acc"])),
                 advection=p["adv"],diffusion=p["diffusion"],
                 net_acc=math.fsum((p["adv"],p["diffusion"],p["local_acc"])))
    if not all(v is None or math.isfinite(v) for v in terms.values()):
        raise ValueError("Nonfinite face result")
    return terms


def pairs(path):
    groups = {}
    with path.open() as f:
        for row in csv.DictReader(f):
            zone = int(row["zone"])
            if zone in (1,2):
                zones = groups.setdefault(int(row["step"]),{})
                if zone in zones:
                    raise ValueError("Duplicate central row")
                zones[zone] = {k:float(v) for k,v in row.items()}
    if not groups or any(set(z)!={1,2} for z in groups.values()):
        raise ValueError("Expected both sides of first interior face")
    return groups


def report(root,out):
    cfg = tomllib.loads((root/"config.toml").read_text())
    halo = tomllib.loads((root/"boundary.toml").read_text())["ext_halo"]
    mesh = cfg["mesh"]
    if (mesh["geometry"]!="spherical" or mesh["mode"]!="eulerian" or not mesh["regular_centre"]
            or mesh["inner_mass"]!=0 or cfg["hydro"]["gravity"]!="newtonian"):
        raise ValueError("Expected fixed spherical Newtonian cloud with regular centre")
    cells, parcels = (pairs(out/name) for name in ("convection.csv","parcels.csv"))
    if cells.keys()!=parcels.keys():
        raise ValueError("Different parcel and convection steps")
    for step in sorted(cells):
        config, t, state = read(root/"ck"/f"ck_{step:09d}.h5")
        if checkpoint_config(config)!=cfg:
            raise ValueError("Different checkpoint configuration")
        if state["r"][0]!=0 or state["r"][1]>halo["r_tab"][0]:
            raise ValueError("First shell must be inside constant halo core")
        for k,c in cells[step].items():
            p = parcels[step][k]
            if (c["time_s"]!=t or c["r_outer_cm"]!=state["r"][k] or
                    c["dm_g"]!=state["rho"][k-1]*shell_volume(state["r"][k-1],state["r"][k]) or
                    c["T_K"]!=state["T"][k-1] or c["rho"]!=state["rho"][k-1] or
                    c["w"]!=state["w"][k] or p["face"]!=k+1 or p["r_cm"]!=c["r_outer_cm"] or
                    p["flux"]!=c["F_conv"] or any(p[f]!=c[f] for f in ("w","sup","loss","cp","delta"))):
                raise ValueError(f"Inconsistent step {step} shell {k}")
        yield dict(step=step,time_s=t,**split_face(cells[step][1],cells[step][2],parcels[step][1],
                                                 cfg["convection"]["alpha_mlt"],halo["rho_tab"][0]))


if __name__=="__main__":
    data = list(report(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
