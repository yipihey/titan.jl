"""Recompute Explorer gas-work reference powers from a pinned Eulerian slice."""
import csv
from pathlib import Path
import sys
import tomllib

from check_formation_work import gravity_work
from cloud_centre import M_SUN, L_SUN
from cloud_prefix import pinned_provenance
from compare_cloud_states import checkpoint_frames


def reference(root,first,last):
    pinned_provenance(root,root/"pin/prefix.sha256",range(first,last+1))
    halo=tomllib.loads((root/"boundary.toml").read_text())["ext_halo"]
    for _,step,state in checkpoint_frames(root,first,last):
        r=state["r"]
        n=max(k for k,x in enumerate(r) if x<=halo["r_tab"][0])-1
        if not 0<n<len(r)-2:
            raise ValueError("Expected inner halo with a complete donor stencil")
        cells={k:dict(radius_cm=r[k],u_cm_s=state["u"][k],mass_sun=state["m"][k]/M_SUN,
                      rho=state["rho"][k-1]) for k in range(1,n+3)}
        for k,face in enumerate(gravity_work(cells,halo,n),1):
            yield int(step["step"]),k,face.correction/L_SUN


if __name__=="__main__":
    root,out=map(Path,sys.argv[1:3])
    with out.open("x",newline="") as f:
        table=csv.writer(f)
        table.writerow(["step","shell","gravity"])
        table.writerows(reference(root,*map(int,sys.argv[3:])))
