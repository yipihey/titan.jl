"""Audit trial mass and energy changes from fixed spherical cloud replays.

Use the run and refinement directory with the same --trial-reference and
--window-s as refine_cloud_step.jl. The replay must include --shells.
Use --centre to include the endpoint velocities and temperature contrasts.
"""
import argparse
import csv
import math
from pathlib import Path
import sys
import tomllib

from cloud_acoustics import connected_outward
from compare_cloud_states import read, shell_volume
from refinement_cost import cost, stamp
from refinement_heat import validate_pass


def mass_change(radii, before, after):
    # Difference the stored densities before multiplying by volume. A
    # difference of rounded total masses can erase the entire increment.
    if radii[0] != 0:
        raise ValueError("Missing origin")
    increments, spacings = [], []
    for r, R, x, y in zip(radii[:-1], radii[1:], before, after, strict=True):
        if not (0 < x < math.inf and 0 < y < math.inf):
            raise ValueError("Invalid shell density")
        v = shell_volume(r,R)
        increments.append(v * (y-x))
        spacings.append(v * max(math.ulp(x),math.ulp(y)))
    return dict(delta_g=math.fsum(increments),gross_g=math.fsum(map(abs,increments)),
                spacing_g=math.fsum(spacings))


def centre_sample(state):
    u,T = state["u"],state["T"]
    if len(T)<3 or len(u)!=len(T)+1 or not all(map(math.isfinite,T[:3])):
        raise ValueError("Need three central shells with matching face velocities")
    return dict(origin_u_cm_s=u[0],first_face_u_cm_s=u[1],
                connected_outward=connected_outward(u),centre_minus_next_K=T[0]-T[1],
                third_minus_second_K=T[2]-T[1])


def fixed_inflow(root):
    mesh = tomllib.loads((root/"config.toml").read_text())["mesh"]
    b = tomllib.loads((root/"boundary.toml").read_text())
    if not (mesh["mode"] == "eulerian" and mesh["geometry"] == "spherical" and
            mesh["regular_centre"] and b["outer_kind"] == "inflow" and
            b["rho_outer"] > 0 and b["u_outer"] < 0):
        raise ValueError("Expected fixed spherical mesh with prescribed inflow")
    return b["rho_outer"],b["u_outer"]


def audit(root, out, *, centre=False, **kwargs):
    levels = list(cost(root,out,**kwargs))
    step = levels[0]["step"]
    config,_,before = read(root/"ck"/f"ck_{step-1:09d}.h5")
    rho,u=fixed_inflow(root)
    r = before["r"]
    mdot = -4*math.pi*r[-1]**2*rho*u
    with (out/"shells.csv").open() as data, (out/"substeps.csv").open() as steps:
        rows, intervals = csv.DictReader(data), csv.DictReader(steps)
        for level in levels:
            n = level["bins"]
            cfg,t,after = read(out/f"bins-{n}.h5",precise=True)
            if cfg != config or after["r"] != r:
                raise ValueError("Configuration or grid mismatch")
            state = list(zip(before["rho"],before["T"],strict=True))
            sub = [next(intervals) for _ in range(level["accepted"])]
            for i in sub:
                validate_pass(rows,i,r[1:],state)
            if state != list(zip(after["rho"],after["T"],strict=True)) or t != stamp(sub[-1],"time"):
                raise ValueError("Inconsistent endpoint")
            def total(key):
                return math.fsum(float(x[key]) for x in sub)
            dt = total("dt_used")
            m = mass_change(r,before["rho"],after["rho"])
            change = total("dE_tot")
            work = total("flux_work")
            source = total("src_net")
            residual = math.fsum((change,work,-source))
            if abs(residual-total("imbalance")) > 8*math.ulp(math.fsum(
                    abs(float(i[k])) for i in sub for k in ("dE_tot","flux_work","src_net"))):
                raise ValueError("Inconsistent energy ledger")
            start,lo = stamp(sub[0],"from")
            yield dict(step=step,bins=n,accepted=len(sub),duration_s=dt,
                       clock_s=math.fsum((*t,-start,-lo)),inflow_g=mdot*dt,**m,
                       missing_g=mdot*dt-m["delta_g"],dE_erg=change,work_erg=work,
                       sources_erg=source,imbalance_erg=residual,
                       absolute_imbalance_erg=math.fsum(abs(float(x["imbalance"])) for x in sub),
                       **(centre_sample(after) if centre else {}))
        if next(rows,None) is not None or next(intervals,None) is not None:
            raise ValueError("Unreported replay data")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--window-s",type=float)
    parser.add_argument("--trial-reference",type=Path)
    parser.add_argument("--centre",action="store_true")
    rows = list(audit(**vars(parser.parse_args())))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
