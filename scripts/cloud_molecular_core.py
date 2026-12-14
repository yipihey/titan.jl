"""Measure contiguous central gas with at least half its H nuclei in H₂.

Values come from checkpoint doubles. Check classification against the
saved profile precision separately. No interpolation at the outer face.
Use --fixed-shell N to measure gas, molecular content, production and
net radiative loss inside the same N shells as the threshold moves.
"""
import argparse
import csv
import math
from pathlib import Path
import sys
import tomllib

from cloud_chemistry import integrated, measure, binding, M_H
from compare_cloud_states import checkpoint_frames, shell_volume

M_SUN = 1.98847e33


def extent(fractions):
    if not fractions or not all(0 <= x <= 1 for x in fractions):
        raise ValueError("Invalid fraction of H nuclei in H₂")
    return next((i for i,x in enumerate(fractions) if x < 0.5), len(fractions))


def fixed_sphere(rows,radii,losses):
    """Instantaneous values inside one fixed radius on an Eulerian grid."""
    if not rows or len(losses)!=len(rows) or len(radii)!=len(rows)+1 or radii[0]!=0:
        raise ValueError("Expected complete central shells")
    if not all(0<r["rho"]<math.inf and 0<r["nH_tot"]<math.inf and 0<=r["xH2"]<=1 for r in rows):
        raise ValueError("Invalid gas or molecular abundance")
    volumes = [shell_volume(a,b) for a,b in zip(radii,radii[1:])]
    def total(name):
        return math.fsum(v*r[name] for v,r in zip(volumes,rows))
    production = integrated(rows,radii)
    power = binding(rows,radii,losses)
    nuclei = 2*production["molecules"]
    return dict(shell=len(rows),fixed_radius_cm=radii[-1],gas_msun=total("rho")/M_SUN,
                h2_msun=nuclei*M_H/M_SUN,mean_xH2=nuclei/total("nH_tot"),
                net_molecules_s=production["net_s"],binding_erg_s=power["binding_erg_s"],
                line_loss_erg_s=power["line_loss_erg_s"])


def history(run, first, last, fixed_shell=None):
    fixed_grid = None
    if fixed_shell is not None:
        cfg = tomllib.loads((run/"config.toml").read_text())
        if cfg["mesh"]["geometry"]!="spherical" or cfg["microphysics"]["kinetics"]!="primordial_coupled":
            raise ValueError("Expected spherical primordial gas")
    for frame, row, state in checkpoint_frames(run, first, last):
        x = state["x_chem_2"]
        r, m, rho = state["r"], state["m"], state["rho"]
        if r[0] != 0 or len(r) != len(x)+1 or len(m) != len(r):
            raise ValueError("Expected complete spherical grid from the origin")
        n = extent(x)
        rounded = extent(frame["xH2"])
        mass = math.fsum(rho[k]*shell_volume(r[k],r[k+1]) for k in range(n))
        extra = {}
        if fixed_shell is not None:
            if not 1<=fixed_shell<=len(x):
                raise ValueError("Fixed shell is outside the grid")
            grid = r[:fixed_shell+1]
            if fixed_grid is not None and grid!=fixed_grid:
                raise ValueError("Moving aperture")
            fixed_grid = grid
            rows = [measure(frame,row,state,k) for k in range(fixed_shell)]
            extra = fixed_sphere(rows,grid,frame["h2_line_net"][:fixed_shell])
        yield dict(step=int(row["step"]),time_s=float(row["t_s"]),central_xH2=x[0],
                   origin_g=m[0],zones=n,profile_zones=rounded,radius_cm=r[n],
                   mass_msun=m[n]/M_SUN if n else 0.,
                   integrated_msun=mass/M_SUN,profile_boundary_cm=r[rounded],
                   profile_boundary_msun=m[rounded]/M_SUN if rounded else 0.,**extra)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("first", type=int)
    parser.add_argument("last", type=int)
    parser.add_argument("--fixed-shell",type=int)
    args = parser.parse_args()
    writer = None
    for row in history(args.run, args.first, args.last, args.fixed_shell):
        if writer is None:
            writer = csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
