"""Test the HD transition in two independent cloud lineages, including failed attempts."""
import json
import math
from pathlib import Path
import sys

from check_hd_cycle import check_rows
from cloud_chemistry import measure
from cloud_line_budget import budgets, summary
from cloud_molecular_history import samples
from cloud_prefix import pinned_provenance, recorded_span
from compare_cloud_states import read
from compare_projection_window import records, save
from force_window import saved_frames
from refinement_cost import stamp

JOIN = 1862.606660650243
SOLVERS = {95:"5cca66b4375fc5eb9ce5d0da346754240602c9fc",
           96:"6607545c565d626c57a2536a90d3b4e5048c1388"}


def audit(root,run):
    cloud,probe = root/f"r{run}",root/f"cycle{run}"
    pin = cloud/"pin"
    first,last = recorded_span(pin,1)
    assert last>first
    assert json.loads((cloud/"provenance.json").read_text())["git"]==SOLVERS[run]
    steps = list(records(pin/"solver.csv"))
    states = list(samples(cloud,pin))
    energies = list(budgets([pin],anchor=(first,stamp(states[0],"time"))))
    assert len(energies)==len(steps)==last-first
    history = list(records(probe/"cycle.csv"))
    rounding = records(probe/"rounding.csv")
    central,rows = [],[]
    frames = saved_frames(cloud,first,last,precise=True)
    for sample,raw,err,(i,time,frame) in zip(states,history,rounding,frames,strict=True):
        cycle = {k:float(v) for k,v in raw.items()}
        assert i==int(raw["step"])==sample["step"]==int(err["step"])
        assert stamp(raw,"time")==stamp(sample,"time")==time
        assert all(map(math.isfinite,cycle.values()))
        _,epoch,s = read(cloud/f"ck/ck_{i:09d}.h5",precise=True)
        assert epoch==time and cycle["T"]==s["T"][0]==sample["T_K"]
        assert cycle["h2_net"]==float(err["h2_net"])
        dt = sample["dt_s"]
        central.append(measure(frame,dict(step=i,t_s=time[0],dt_s=dt),s,0))
        assert math.isclose(cycle["nH_tot"],sample["nH_tot"],rel_tol=4*sys.float_info.epsilon)
        # Both rates count molecules per cubic centimetre per second.
        # In a pure H2 + D <-> H + HD exchange their sum vanishes.
        total = math.fsum((cycle["h2_net"],cycle["hd_net"]))
        above = sum(T>2000 for T in s["T"])
        rows.append(dict(run=run,step=i,time_s=time[0],time_lo_s=time[1],dt_s=dt,
            T_K=cycle["T"],above_2000=above,nH_tot=cycle["nH_tot"],
            xH2=sample["xH2"],xHD=s["x_chem_6"][0],
            h2_net=cycle["h2_net"],hd_net=cycle["hd_net"],combined=total,
            exchange=cycle["exchange"],hd_three=cycle["hd_three"],h2_three=cycle["h2_three"],
            equilibrium_ratio=cycle["ratio"],tau_s=cycle["tau_s"],dt_over_tau=dt/cycle["tau_s"] if dt else None,
            h2_rounding=float(err["original_error"]),gmres=sample["gmres"],
            rejected_gmres=sample["rejected_gmres"],transfers=sample["transfers"]))
    check_rows(history,central,first,last)
    def count(k):
        return sum(int(s[k]) for s in steps)
    work = dict(run=run,first=first,last=last,seconds=math.fsum(float(s["dt_s"]) for s in steps),
                gmres=count("gmres"),accepted_newton=count("newton"),transfers=count("h2_transfers"),
                stage_retries=count("rejected_newton"),time_retries=count("rejected_error"),
                be=sum(s["mode"]!="trbdf2" for s in steps),**summary(energies))
    assert work["gmres"]==rows[-1]["gmres"] and work["transfers"]==rows[-1]["transfers"]
    return rows,work


def verify(root,out):
    for key in ("config.toml","Manifest.toml","boundary.toml"):
        assert (root/"r95"/key).read_bytes()==(root/"r96"/key).read_bytes()
    left,a = audit(root,95)
    right,b = audit(root,96)
    for rows in (left,right):
        assert rows[0]["step"]==422 and rows[0]["T_K"]<=JOIN<rows[1]["T_K"]
    # Verify that the early history and the crossing slice actually
    # share their input files, handoff state and two-word clock.
    pin = root/"prefix96"
    assert recorded_span(pin,1)==(0,422)
    digest = pinned_provenance(root/"r96",pin/"prefix.sha256",[422])
    early = list(records(root/"full96.csv"))
    assert len(early)==423 and all(int(r["step"])==i and r["provenance"]==digest
                                   for i,r in enumerate(early))
    for i,energy in enumerate(budgets([pin]),1):
        assert stamp(early[i],"time")==stamp(energy,"time")
    assert i==422 and stamp(early[-1],"time")==stamp(right[0],"time")
    assert all(float(early[-1][k])==right[0][k] for k in ("T_K","xH2"))
    assert max(r["above_2000"] for r in left)==0
    assert right[-1]["T_K"]>2000 and right[-1]["above_2000"]>0
    assert stamp(right[-1],"time")>stamp(left[-1],"time")
    out.mkdir()
    save(out/"chemistry.csv",left+right)
    save(out/"work.csv",[a,b])


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    verify(*map(Path,sys.argv[1:]))
