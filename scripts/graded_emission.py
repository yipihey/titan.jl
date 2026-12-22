"""Locate the shells carrying the H2 line and chemical signals at Run 106 milestones."""
import csv
import json
from math import fsum,isfinite
from pathlib import Path
import sys

from audit_inner_density import crossing, SOURCES, M_H, X
from cloud_prefix import file_digest
from compare_cloud_forces import snapshot
from compare_line_profiles import endpoint


def region(values,radii,inner):
    weights = list(map(abs,values))
    total = fsum(weights)
    if (len(radii)!=len(weights)+1 or not isfinite(total) or not 0<inner<=len(weights)
            or radii[0]!=0 or not all(isfinite(b) and a<b for a,b in zip(radii,radii[1:]))):
        raise ValueError("Invalid shell profile")
    if not total:
        return dict(inner_fraction=None,half_shell=None,left_cm=None,right_cm=None,shell90=None)
    def enclosing(fraction):
        return next(i for i in range(1,len(radii)) if fsum(weights[:i])>=total*fraction)
    k = enclosing(.5)
    return dict(inner_fraction=fsum(weights[:inner])/total,half_shell=k,
                left_cm=radii[k-1],right_cm=radii[k],shell90=enclosing(.9))


def milestones(root):
    if json.loads((root/"provenance.json").read_text())["git"]!=SOURCES[101]:
        raise ValueError("Expected the graded 101-shell source")
    with (root/"diagnostics.csv").open() as f:
        rows = list(csv.DictReader(f))
    for n in range(6,16):
        k = crossing(rows,n)
        if file_digest(root/"milestones"/f"primordial_nH_1e{n}.h5") != file_digest(root/"ck"/f"ck_{k:09d}.h5"):
            raise ValueError("Milestone mismatch")
        snap = snapshot(root,k)
        r = snap.state["r"]
        if (len(r)!=102 or r[0]!=0 or snap.config["microphysics"]["x_primordial"]!=X
                or not snap.state["rho"][0]*X/M_H>=10**n):
            raise ValueError("Unexpected grid or central density")
        shells = list(endpoint(root,k,snap,integrals=True))
        for key in ("line_erg_s","gas_loss_erg_s","net_molecules_s"):
            yield dict(logn=n,step=k,field=key,inner_cm=r[36],
                       **region([s[key] for s in shells],r,36))


if __name__=="__main__":
    rows = list(milestones(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
