"""Track H₂ formation, line losses and solver work in a pinned cloud segment.

python3 -B scripts/cloud_molecular_history.py SEGMENT PIN_DIRECTORY
Pass --crossings to report first saved brackets instead of all steps.
This reads a handoff followed by complete TR-BDF2 or backward Euler checkpoints and profiles.
"""
import argparse
import csv
import math
from pathlib import Path
import sys
import tomllib

from cloud_chemistry import binding, integrated, measure
from cloud_heat import M_SUN
from cloud_prefix import STAGES, history, pinned_provenance, recorded_span, valid_advance
from compare_cloud_states import checkpoint_config, read, shell_volume
from force_window import saved_frames
from lw_budget import band, endpoint, shares
from native_collapse import verify_lines


def samples(root,pin):
    first,last = recorded_span(pin,1)
    if first==last:
        raise ValueError("Need a step after the handoff")
    provenance = pinned_provenance(root,pin/"prefix.sha256",range(first,last+1))
    cfg = tomllib.loads((root/"config.toml").read_text())
    micro = cfg["microphysics"]
    if not (cfg["mesh"]["geometry"]=="spherical" and cfg["mesh"]["mode"]=="eulerian"
            and micro["kinetics"]=="primordial_coupled" and micro["include_nucnet"]
            and micro["include_deuterium"] and micro["include_h2_ali"]):
        raise ValueError("Expected the fixed primordial cloud with coupled line transfer")
    group,scale = band(cfg["radiation"]["edges_ev"])
    def ledger(name):
        ids = ((i,None) for i in range(first+1,last+1))
        return history(pin/(name+".csv"),ids)[1]
    costs = ledger("solver")
    balances = ledger("conservation")
    ids = ((int(r["step"]),label) for r in costs for label in STAGES[r["mode"]])
    stages = iter(history(pin/"h2_stages.csv",ids)[1])
    linear = lost = transfers = 0
    wall = escaped = 0.
    for i,clock,frame in saved_frames(root,first,last,precise=True):
        header,stamp,state = read(root/f"ck/ck_{i:09d}.h5",precise=True)
        if checkpoint_config(header)!=cfg or stamp!=clock:
            raise ValueError("Checkpoint inputs or clock disagree")
        if i==first:
            grid = state["r"]
            dt,defect = 0.,None
        else:
            j = i-first-1
            cost = costs[j]
            dt = float(cost["dt_s"])
            if (not valid_advance(previous,stamp,dt)
                    or stamp!=(float(cost["time_s"]),float(cost["time_lo_s"])) or state["r"]!=grid):
                raise ValueError("Unexpected step, changed grid or missing clock")
            mode = cost["mode"]
            accepted = [next(stages) for _ in STAGES[mode]]
            defect = verify_lines(accepted,balances[j],dt,cfg["solver"]["h2_coupling_tol"],mode=mode)
            rejected = int(cost["gmres"])-sum(int(r["gmres"]) for r in accepted)
            if rejected<0 or rejected and not (int(cost["rejected_error"])+int(cost["rejected_newton"])):
                raise ValueError("Unexplained linear work")
            linear += int(cost["gmres"])
            lost += rejected
            transfers += int(cost["h2_transfers"])
            wall += float(cost["wall_s"])
            escaped += float(balances[j]["h2_escaped_erg"])
        previous = stamp
        sample = dict(step=i,t_s=stamp[0],dt_s=dt)
        rows = [measure(frame,sample,state,k) for k in range(len(grid)-1)]
        c = rows[0]
        total = integrated(rows,grid)
        power = binding(rows,grid,frame["h2_line_net"])
        # Count only complete contiguous shells. Never extend through
        # dissociated gas to include a detached molecular layer.
        edge = next((k for k,r in enumerate(rows) if r["xH2"]<0.5),len(rows))
        if not all(0<=r["xH2"]<=1 for r in rows):
            raise ValueError("Invalid molecular fraction")
        if not all(a<b<math.inf for a,b in zip(state["m"],state["m"][1:])):
            raise ValueError("Non-increasing enclosed mass")
        mass = state["m"][edge]-state["m"][0]
        by_density = math.fsum(state["rho"][k]*shell_volume(grid[k],grid[k+1]) for k in range(edge))
        lw = endpoint(frame,state,dt,group,scale)
        yield dict(provenance=provenance,step=i,time_s=stamp[0],time_lo_s=stamp[1],dt_s=dt,
            rho=c["rho"],nH_tot=c["nH_tot"],T_K=c["T_K"],xH2=c["xH2"],
            core_shells=edge,core_cm=grid[edge],core_msun=mass/M_SUN,
            core_density_msun=by_density/M_SUN,core_mass_gap=(by_density-mass)/mass if edge else None,
            central_neutral=c["neutral"],central_net=c["net"],
            central_neutral_over_forward=c["neutral_over_forward"],
            central_binding_over_lines=power["centre_ratio"],cloud_binding_over_lines=power["ratio"],
            cloud_line_loss_erg_s=power["line_loss_erg_s"],cloud_neutral_s=total["neutral_s"],
            cloud_net_s=total["net_s"],channel_gap=total["max_channel_error"],
            max_lw_share=shares(frame,group)["max_lw_share"],
            lw_exposure=lw["dt_forward_bound"] if i>first else None,
            coupling=defect,escaped_erg=escaped,gmres=linear,rejected_gmres=lost,
            transfers=transfers,wall_s=wall)


def crossings(data):
    """No interpolation. Both bounds are actual saved states."""
    events = [("nH_tot",10.**k) for k in range(5,17)]+[("xH2",v) for v in (0.01,0.1,0.5,0.9)]
    for a,b in zip(data,data[1:]):
        for key,target in events.copy():
            if a[key]<target<=b[key]:
                events.remove((key,target))
                yield dict(key=key,target=target,step_lo=a["step"],step_hi=b["step"],
                           **{f"{name}_{label}":r[name] for name in ("time_s","time_lo_s",
                              "nH_tot","T_K","xH2","core_msun","central_binding_over_lines",
                              "cloud_binding_over_lines","escaped_erg","wall_s")
                              for label,r in (("lo",a),("hi",b))})


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("pin",type=Path)
    parser.add_argument("--crossings",action="store_true")
    args = parser.parse_args()
    result = list(samples(args.root,args.pin))
    if args.crossings:
        result = list(crossings(result))
    if not result:
        parser.error("No samples or crossings in this interval")
    output = csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    output.writeheader()
    output.writerows(result)
