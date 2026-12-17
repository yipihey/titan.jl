"""Screen fixed-sphere endpoint LW effects using the native inclusive column."""
import csv
import math
from pathlib import Path
import sys
import tomllib
from types import SimpleNamespace

from check_lw_shells import K,M_H,band,columns,shield
from cloud_chemistry import rate
from cloud_prefix import recorded_span, pinned_provenance
from compare_cloud_states import checkpoint_frames
from lw_budget import endpoint


def report(root):
    start,end=recorded_span(root/"pin",1)
    config=tomllib.loads((root/"config.toml").read_text())
    group,factor=band(config["radiation"]["edges_ev"])
    pinned_provenance(root,root/"pin/prefix.sha256",range(start,end+1))
    if group!=3:
        raise ValueError("Unexpected LW group")
    for f,s,x in checkpoint_frames(root,start+1,end):
        dt=float(s["dt_s"])
        c=endpoint(f,x,dt,group,factor)
        peak=absorption=net=0.
        unshielded_shell=direct_shell=net_shell=None
        snap=SimpleNamespace(state=x)
        for k,n,col in columns(snap,zones=len(x["rho"])):
            frac=shield(col,math.sqrt(K*x["T"][k]/M_H)*1.e-5)
            raw=factor*x["E_3"][k]*dt
            direct=frac*raw
            effect=dt*abs(rate(f,"lw",k))/(n*x["x_chem_2"][k]/2)
            if not (0<frac<=1 and 0<=direct<=raw<math.inf and math.isfinite(effect)):
                raise ValueError("Invalid exposure")
            if raw>=peak:
                peak,unshielded_shell=raw,k+1
            if direct>=absorption:
                absorption,direct_shell=direct,k+1
            if effect>=net:
                net,net_shell=effect,k+1
        if peak!=c["dt_forward_bound"] or unshielded_shell!=c["peak_zone"]:
            raise ValueError("Inconsistent unshielded peak")
        yield dict(step=s["step"],dt_s=dt,central_column_cm2=col,central_shield=frac,
            central_forward=direct,central_net_abs=effect,unshielded=peak,unshielded_shell=unshielded_shell,
            shielded=absorption,shielded_shell=direct_shell,net_abs=net,net_shell=net_shell)


if __name__=="__main__":
    data=list(report(Path(sys.argv[1])))
    out=csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    out.writeheader()
    out.writerows(data)
