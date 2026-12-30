"""Compare equal-clock timestep trials, checking accepted work and endpoint structure."""
import csv
import math
from pathlib import Path
import sys

from cloud_prefix import file_digest, valid_advance
from compare import rows
from compare_cloud_states import checkpoint_config, read
from graded_interval import stamp
from profiles import MSUN, RSUN, shell
from core_contraction import radius
from refinement_cost import remaining


def accounting(steps, details, first, start, end, tolerance):
    if len(steps)<2 or len(steps)!=len(details) or steps[-1]["label"]!="restart":
        raise ValueError("missing replay records")
    for k in ("step","time","time_lo","dt_used","escaped_erg","held_erg","imbalance"):
        if steps[-1][k]!=steps[-2][k]:
            raise ValueError("restart ledger mismatch")
    if details[-1]["label"]!="restart" or details[-1]["step"]!=steps[-1]["step"]:
        raise ValueError("missing restart detail")
    steps,details = steps[:-1],details[:-1]
    clock = start
    repeat = []
    for i,(s,d) in enumerate(zip(steps,details,strict=True),first+1):
        if (s["label"]!="both" or d["label"]!="both" or int(s["step"])!=i or
                d["step"]!=s["step"] or not valid_advance(clock,stamp(s),float(s["dt_used"])) or
                not all(math.isfinite(float(v)) for r in (s,d) for k,v in r.items() if k!="label") or
                not 0<=float(s["closure"])<=tolerance or float(s["wall"])<=0 or int(d["bytes"])<0 or
                min(int(d["reject_newton"]),int(d["reject_error"]))<0):
            raise ValueError(f"invalid accepted step {i}")
        clock = stamp(s)
        if int(d["reject_newton"])+int(d["reject_error"])>0:
            repeat.append(float(s["wall"]))
    if clock!=end:
        raise ValueError("different endpoint")
    def total(key,records=steps):
        return math.fsum(float(r[key]) for r in records)
    wall = total("wall")
    seconds = remaining(start,end)
    return dict(seconds=seconds,steps=len(steps),wall_s=wall,sim_s_per_s=seconds/wall,
                mean_dt_s=seconds/len(steps),mean_wall_s=wall/len(steps),
                compile_s=total("compile"),allocated_GB=total("bytes",details)/1e9,
                gc_s=total("gc_s",details),transfers=int(total("transfers")),
                gmres=int(total("gmres")),retried=len(repeat),retried_wall_s=math.fsum(repeat),
                escaped_erg=total("escaped_erg"),held_erg=total("held_erg"),
                imbalance_erg=total("imbalance"),
                unsigned_erg=math.fsum(abs(float(s["imbalance"])) for s in steps))


def structure(state,reference):
    if state["r"]!=reference["r"]:
        raise ValueError("grid mismatch")
    diff = {}
    for key in ("rho","T","x_chem_2","u","F_2"):
        a,b = reference[key],state[key]
        delta = [abs(v-u) for u,v in zip(a,b,strict=True)]
        j = delta.index(max(delta))
        norm = max(map(abs,a))
        diff[key+"_max_abs"] = delta[j]
        diff[key+"_ref"] = a[j]
        diff[key+"_trial"] = b[j]
        diff[key+"_rel_sup"] = delta[j]/norm if norm else ""
        diff[key+"_radius_Rsun"] = state["r"][j+int(key not in ("u","F_2"))]/RSUN
    return dict(rho_c=state["rho"][0],T_c=state["T"][0],xH2_c=state["x_chem_2"][0],**diff)


def core(state):
    """Track fixed mass coordinates even if the density crossing moves past the target."""
    m, r, temp = state["m"], state["r"], state["T"]
    if (len(m)!=len(r) or len(m)!=len(temp)+1 or m[0]!=0 or r[0]!=0 or
            any(not (0<=a<b and math.isfinite(b)) for v in (m,r) for a,b in zip(v,v[1:])) or
            any(not (t>0 and math.isfinite(t)) for t in temp)):
        raise ValueError("invalid core profile")
    lo, hi = 1e-4*MSUN, 1e-3*MSUN
    mean, cells = shell(m, temp, lo, hi)
    return dict(R_1em3_Rsun=radius(m,r,hi)/RSUN, T_1em4_1em3_K=mean, band_cells=cells)


def compare(parent,root,first,last,target,labels):
    inputs = [(i,file_digest(parent/"ck"/f"ck_{i:09d}.h5")) for i in (first,last)]
    cfg,start,initial = read(parent/"ck"/f"ck_{first:09d}.h5",precise=True,include_h2=False)
    base = checkpoint_config(cfg)["solver"]["dterr_rtol"]
    canonical = None
    for label,factor in labels:
        path = root/label
        if [(int(r["step"]),r["hash"]) for r in rows(path/"inputs.csv")]!=inputs:
            raise ValueError("parent mismatch")
        steps = list(rows(path/"steps.csv"))
        details = list(rows(path/"detail.csv"))
        expected = checkpoint_config(cfg)
        expected["solver"]["dterr_rtol"] = base*factor
        work = accounting(steps,details,first,start,(target,0.),expected["solver"]["h2_coupling_tol"])
        output = path/f"step-{steps[-2]['step']}.h5"
        c,t,state = read(output,precise=True,include_h2=False)
        config = checkpoint_config(c)
        if canonical is None:
            ref = state
            canonical = checkpoint_config(c)
        # Newer checkpoint writers may serialize defaults absent from the input.
        # All outputs must agree exactly except for the prescribed tolerance.
        canonical["solver"]["dterr_rtol"] = base*factor
        if (config!=canonical or any(config[section][k]!=v for section,fields in expected.items()
                for k,v in fields.items()) or t!=(target,0.) or initial["r"]!=state["r"]):
            raise ValueError("changed configuration, endpoint or grid")
        yield dict(label=label,rtol=base*factor,**work,**structure(state,ref),**core(state),sha256=file_digest(output))


if __name__=="__main__":
    mode,parent,root = sys.argv[1:]
    case = {"accretion":(5200,5500,136594571930000.,[("opaque",1),("loose",4)]),
            "contraction":(590,673,136594465318626.,[("native",1),("tight",0.25),("sixtyfour",64)]),
            "depletion":(555,590,136594465184960.,[("native",1),("four",4),("sixteen",16),("sixtyfour",64)])}
    records = list(compare(Path(parent),Path(root),*case[mode]))
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
