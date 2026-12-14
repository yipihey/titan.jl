"""Compare two nested z19 runs when the coarse endpoint falls inside a fine step.

Use the coarse free replay and a fine --exact-window replay. Reproduce the
full fine step separately. Compare the four gas states on shared shells at
one physical time. Neither replay is a new managed step.
"""
import math
from pathlib import Path
import subprocess
import sys

from check_supported_grid import support_pair, PC_CM, M_SUN
from check_radiation_trace import rows, save
from cloud_prefix import pinned_provenance, clock_after
from compare_cloud_states import read, shell_volume
from refinement_cost import cost, remaining, stamp


def load(root, manifest, folder, step, target, window):
    pinned_provenance(root,manifest,[0,step-1,step])
    def ck(k):
        return root/"ck"/f"ck_{k:09d}.h5"

    cfg, start, before = read(ck(step-1),precise=True)
    archived_cfg, end, original = read(ck(step),precise=True)
    if archived_cfg != cfg or before["r"] != original["r"]:
        raise ValueError("Changing configuration or radii")
    options = {}
    control = folder
    if window:
        dt = remaining(start,target)
        if not start < target < end or clock_after(start,dt) != target:
            raise ValueError("Target is not a one-step window within this interval")
        options = dict(window_s=dt,exact_window=True)
        control = folder/"reference"
    elif end != target:
        raise ValueError("Different reference time")
    subprocess.run(["h5diff","-q",ck(step),control/"bins-1.h5"],check=True)
    costs = list(cost(root,folder,**options))
    states = {}
    summaries = []
    earlier = [r for r in rows(root/"conservation.csv") if int(r["step"]) < step]
    if [int(r["step"]) for r in earlier] != list(range(1,step)):
        raise ValueError("Incomplete previous line history")
    for work, res in zip(costs,rows(folder/"resolution.csv"),strict=True):
        bins = work["bins"]
        model, t, state = read(folder/f"bins-{bins}.h5",precise=True)
        if not (model==cfg and target==t==stamp(res,"time") and work["step"]==step and
                bins==int(res["bins"]) and state["r"]==before["r"] and
                (state["T"][0],state["rho"][0],state["x_chem_2"][0])==
                (float(res["T"]),float(res["rho"]),float(res["xH2"]))):
            raise ValueError("Inconsistent replay state")
        if not (state["r"][0]==state["u"][0]==0 and min(state["rho"])>0 and min(state["T"])>0):
            raise ValueError("Invalid central boundary or nonpositive gas")
        sub = [r for r in rows(folder/"substeps.csv") if int(r["bins"])==bins]
        escaped = sum(float(r["escaped_erg"]) for r in sub)
        if escaped != float(res["escaped_erg"]):
            raise ValueError("Inconsistent line energy")
        cumulative = math.fsum([float(r["h2_escaped_erg"]) for r in earlier]+[escaped])
        summaries.append(dict(shells=len(state["T"]), bins=bins, from_step=step-1,
                              from_s=start[0], from_lo_s=start[1], time_s=t[0], time_lo_s=t[1],
                              duration_s=remaining(start,t), accepted=work["accepted"],
                              centre_K=state["T"][0], centre_rho=state["rho"][0],
                              centre_minus_next_K=state["T"][0]-state["T"][1],
                              centre_xH2=state["x_chem_2"][0], escaped_erg=cumulative))
        states[bins] = state
    return summaries,states,costs


def shell(state,i,j):
    r = state["r"]
    mass = [state["rho"][k]*shell_volume(r[k],r[k+1]) for k in range(i,j)]
    total = math.fsum(mass)
    T = math.fsum(m*t for m,t in zip(mass,state["T"][i:j],strict=True))/total
    return dict(T_K=T, rho=total/shell_volume(r[i],r[j]), mass_g=total,
                enclosed_msun=state["m"][j]/M_SUN, u_cm_s=state["u"][j])


def compare(base,first,trial,second,base_pin,fine_pin,folder,out):
    (x,y,faces),edge = support_pair(base,0,trial,0)
    _,target,_ = read(base/"ck"/f"ck_{first:09d}.h5",precise=True)
    coarse,a,ca = load(base,base_pin,folder/"base",first,target,False)
    fine,b,cb = load(trial,fine_pin,folder/"fine",second,target,True)
    if a.keys()!=b.keys() or 1 not in a or len(a)<2:
        raise ValueError("Need the same refinements on each grid")
    data = []
    for bins in a:
        if a[bins]["r"]!=x.initial["r"] or b[bins]["r"]!=y.initial["r"]:
            raise ValueError("Grid moved")
        for i,j in enumerate(faces[1:],1):
            row = dict(bins=bins,shell=i,inside_fit=int(i<=edge),
                       radius_pc=x.initial["r"][i]/PC_CM)
            for prefix,state,lo,hi in (("base",a[bins],i-1,i),("fine",b[bins],faces[i-1],j)):
                row.update({prefix+"_"+k:v for k,v in shell(state,lo,hi).items()})
                sphere = shell(state,0,hi)
                row[prefix+"_sphere_T_K"] = sphere["T_K"]
                row[prefix+"_sphere_rho"] = sphere["rho"]
            data.append(row)
    out.mkdir()
    for name,table in (("summary",coarse+fine),("shells",data),("base-cost",ca),("fine-cost",cb)):
        save(out/(name+".csv"),table)


if __name__=="__main__":
    base,k,fine,j,*paths = sys.argv[1:]
    compare(Path(base),int(k),Path(fine),int(j),*map(Path,paths))
