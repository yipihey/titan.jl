"""Verify Run 76 gravity at the two recorded mass closure excursions."""
import csv
import math
from pathlib import Path
import sys
import tomllib

from compare_cloud_forces import G, gravity_mismatches, halo_mass, snapshot


def detail(archive):
    run = archive/"z100-collapse"
    halo = tomllib.loads((run/"boundary.toml").read_text())["ext_halo"]
    for step in (108,120):
        snap = snapshot(run,step,initial_root=archive/"z100")
        if list(gravity_mismatches(snap,halo,saved_mass=True)):
            raise ValueError("Saved mass does not reproduce gravity")
        differences = set(gravity_mismatches(snap,halo,saved_mass=False))
        if len(differences) != {108:1,120:9}[step]:
            raise ValueError("Expected the measured force discrepancies")
        for i,r in enumerate(snap.state["r"][1:-1],1):
            saved = snap.state["m"][i]
            integrated = math.fsum(snap.mass[:i])
            ext = halo_mass(halo,r)
            delta = -G*(saved-integrated)/(r*r)
            net = snap.frame["mom_net"][i-1]
            yield dict(step=step,face=i,r_cm=r,saved_g=saved,integrated_g=integrated,halo_g=ext,
                       delta_gas_g=saved-integrated,gravity_cm_s2=-G*(saved+ext)/(r*r),
                       net_cm_s2=net,delta_acc_cm_s2=delta,delta_over_net=delta/net if net else None,
                       differs_f32=int(i in differences))


if __name__ == "__main__":
    rows = list(detail(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
