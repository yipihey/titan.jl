"""Check matched clocks and the one-parameter viscosity experiment."""
from math import fsum
from pathlib import Path
import sys

from abn02_density import M_SUN
from check_cloud_resume import compare_checkpoint
from cloud_prefix import clock, clock_after, pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_states import checkpoint_config, read
from compare_cloud_window import targets
from compare_projection_window import records, save


def measure(root,replays,step,face):
    pinned_provenance(root,root/"pin/prefix.sha256",[step-1,step])
    reference = checkpoint(root,step)
    cfg,stop,goal = read(reference,precise=True)
    config,origin,initial = read(checkpoint(root,step-1),precise=True)
    check(cfg==config and 0<face<len(initial["rho"]),"Inconsistent start")
    native = checkpoint_config(cfg)
    check(native["hydro"]["av_zone"]==2,"Unexpected reference length")
    compare_checkpoint(reference,replays/"control"/f"trial-{step}.h5")
    for case,bins,length in (("control",1,2),("short",1,1),("reference",2,2),("half",2,1)):
        expected = checkpoint_config(cfg)
        expected["hydro"]["av_zone"] = length
        here = origin
        directory = replays/case
        steps = list(records(directory/"sequence.csv"))
        check(len(steps)==bins,"Expected one step per bin")
        for i,(s,(target,_)) in enumerate(zip(steps,targets(root,step-1,step,bins),strict=True)):
            path = directory/f"trial-{step+i}.h5"
            model,epoch,end = read(path,precise=True)
            mid,_,stage = read(directory/f"tr-{step+i}.h5",precise=True)
            dt = float(s["dt_s"])
            check(clock(path,precise=True)==(step+i,epoch[0],dt,epoch[1]) and
                  int(s["step"])==step+i and int(s["goal"])==i+1 and
                  epoch==clock_after(here,dt)==target==(float(s["time_s"]),float(s["time_lo_s"])),
                  "Bad clock or step")
            check(model==mid and checkpoint_config(model)==expected and
                  initial["r"]==stage["r"]==end["r"]==goal["r"],"Unexpected change in grid or configuration")
            check((float(s["centre_K"]),float(s["centre_rho"]),float(s["centre_xH2"]))==
                  (end["T"][0],end["rho"][0],end["x_chem_2"][0]),"Bad sequence")
            here = epoch
        check(here==stop,"Missed endpoint")
        def total(key):
            return sum(int(s[key]) for s in steps)
        yield dict(case=case,bins=bins,length=length,face=face,initial_u=initial["u"][face],
                   final_u=end["u"][face],change_g=end["m"][face]-initial["m"][face],
                   mass_Msun=end["m"][face]/M_SUN,T_c=end["T"][0],
                   shell_T=end["T"][face-1],outer_T=end["T"][face],
                   max_dT=max(abs(x-y) for x,y in zip(end["T"],goal["T"])),
                   max_du=max(abs(x-y) for x,y in zip(end["u"],goal["u"])),
                   newton=total("accepted_newton"),gmres=total("gmres"),transfers=total("transfers"),
                   rejects=total("rejected_error")+total("rejected_newton"),
                   imbalance=fsum(float(s["imbalance"]) for s in steps),
                   absolute=fsum(abs(float(s["imbalance"])) for s in steps),
                   h2_escaped=fsum(float(s["escaped_erg"]) for s in steps))


if __name__=="__main__":
    root,trial,out = map(Path,sys.argv[1:4])
    save(out,measure(root,trial,*map(int,sys.argv[4:])))
