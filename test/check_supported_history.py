"""Compare two continuing nested-grid replays at shared subdivision times.

python3 -B test/check_supported_history.py RUN FINE PIN_DIR FINE_PIN_DIR REPLAY OUTPUT [--through GOAL] [--follow COARSE_REPLAY]
"""
import argparse
from itertools import islice
import math
from pathlib import Path
import subprocess
import tomllib

from check_supported_window import support_pair, shell, PC_CM, read, rows, save
from check_retry_window import targets
from cloud_prefix import clock, clock_after, attributes, pinned_provenance
from cloud_acoustics import central_kinematics
from refinement_cost import check_proposals, counts, stamp

START, STOP, BINS = 34, 41, 4


def sequence(root, pin, path, start, goals, radii, *, every=False):
    pinned_provenance(root,pin/"prefix.sha256",[0,START])
    initial = root/"ck"/f"ck_{START:09d}.h5"
    cfg,t,state = read(initial,precise=True)
    assert t==start and state["r"]==radii and radii[0]==0
    assert not (path/"attempts.csv").exists()
    assert [(int(s["goal"]),stamp(s,"time")) for s in rows(path/"targets.csv")] == list(enumerate(goals,1))
    prior = [r for r in rows(pin/"conservation.csv") if int(r["step"])<=START]
    assert [int(r["step"]) for r in prior]==list(range(1,START+1))
    escaped = [float(r["h2_escaped_erg"]) for r in prior]
    proposal = float(attributes(initial,"/meta/dt_next")[0])
    limits = tomllib.loads((root/"config.toml").read_text())["solver"]
    counters = counts(initial)
    goal = 0
    yield state, START, math.fsum(escaped)
    tables = [rows(path/(name+".csv")) for name in ("sequence","radiation","cost")]
    for i,(s,r,c) in enumerate(zip(*tables,strict=True),START+1):
        ck = path/f"trial-{i}.h5"
        config,stop,state = read(ck,precise=True)
        dt = float(s["dt_s"])
        assert config==cfg and state["r"]==radii
        assert i==int(s["step"])==int(c["step"])==int(r["step"])
        assert goal+1==int(s["goal"]) and t<stop<=goals[goal]
        assert clock(ck,precise=True)==(i,stop[0],dt,stop[1])
        assert clock_after(t,dt)==stop==stamp(s,"time") and dt==float(r["dt_s"])
        next_dt = float(attributes(ck,"/meta/dt_next")[0])
        new = counts(ck)
        assert new[0]==counters[0]+1
        row = dict(s,bins=BINS,dt_used=dt,from_s=t[0],from_lo_s=t[1],
                   target_s=goals[goal][0],target_lo_s=goals[goal][1])
        check_proposals([row],proposal,next_dt,(new[1]-counters[1],new[2]-counters[2]),limits,free=True)
        counters,proposal = new,next_dt
        assert float(s["dE_tot"])+float(s["flux_work"])-float(s["src_net"])==float(s["imbalance"])
        assert abs(float(r["signed_erg"]))<=float(r["absolute_erg"])
        assert [float(s[k]) for k in ("centre_K","centre_rho","centre_xH2")]==[
            state[k][0] for k in ("T","rho","x_chem_2")]
        escaped.append(float(s["escaped_erg"]))
        t = stop
        reached = stop==goals[goal]
        if reached:
            goal += 1
        if reached or every:
            yield state, i, math.fsum(escaped)
    assert goal==len(goals)


def follow_clocks(path, target):
    times = []
    for s in rows(path/"sequence.csv"):
        times.append(stamp(s,"time"))
        if times[-1]==target:
            return times
    raise ValueError("No accepted step at requested target")


def pulse(run, pin, path, start, goals, radii, last):
    records = rows(path/"sequence.csv")
    assert START < last <= START+len(records)
    trajectory = sequence(run,pin,path,start,goals,radii,every=True)
    before,_,_ = next(trajectory)
    for (s,i,_),r in zip(islice(trajectory,last-START),records[:last-START],strict=True):
        flow = central_kinematics(before,s)
        drho = [math.log(b/a) for a,b in zip(before["rho"],s["rho"],strict=True)]
        j = max(range(len(drho)),key=lambda k:abs(drho[k]))
        hi,lo = stamp(r,"time")
        assert s["u"][0]==0 and all(v is None or math.isfinite(v) for v in flow.values())
        yield dict(step=i,goal=int(r["goal"]),time_s=hi,time_lo_s=lo,dt_s=float(r["dt_s"]),
                   **flow,peak_shell=j+1,outer_pc=radii[j+1]/PC_CM,dlnrho=drho[j],
                   dlnT=math.log(s["T"][j]/before["T"][j]),T_K=s["T"][j])
        before = s


def compare(base,fine,p,q,folder,out,through=None,follow=None,fine_step=None):
    (x,y,faces),edge = support_pair(base,0,fine,0)
    ref = {int(r["step"]):r for r in rows(p/"solver.csv")}
    goals = targets(ref,START,STOP,BINS)
    start = stamp(ref[START],"time")
    if through is not None and not 1<=through<len(goals):
        raise ValueError("Expected a proper prefix of the comparison schedule")
    fine_path = folder/"fine"
    if fine_step is not None:
        wave = list(pulse(fine,q,fine_path,start,goals,y.initial["r"],fine_step))
    right = sequence(fine,q,fine_path,start,goals,y.initial["r"],every=follow is not None)
    if follow is not None:
        # Each accepted fine step becomes a target. The original target
        # column on the fine replay is still checked against its own schedule.
        times = follow_clocks(fine_path,goals[(through or len(goals))-1])
        for i,(a,b) in enumerate(zip(times,goals),START+1):
            if a!=b:
                break
            subprocess.run(["h5diff","-q",folder/"base"/f"trial-{i}.h5",follow/f"trial-{i}.h5"],check=True)
        goals = times
        left = sequence(base,p,follow,start,goals,x.initial["r"])
        right = islice(right,len(times)+1)
    else:
        left = sequence(base,p,folder/"base",start,goals,x.initial["r"])
        if through is not None:
            left,right = islice(left,through+1),islice(right,through+1)
            goals = goals[:through]
    history = []
    for k,(time,a,b) in enumerate(zip([start,*goals],left,right,strict=True)):
        row = dict(goal=k,time_s=time[0],time_lo_s=time[1])
        for name,(state,i,energy),j in (("base",a,edge),("fine",b,faces[edge])):
            sphere = shell(state,0,j)
            row.update({name+"_"+key:value for key,value in dict(
                step=i,centre_K=state["T"][0],centre_rho=state["rho"][0],centre_xH2=state["x_chem_2"][0],
                sphere_K=sphere["T_K"],sphere_mass_g=sphere["mass_g"],escaped_erg=energy).items()})
        differences = []
        for i in range(1,edge+1):
            coarse,refined = shell(a[0],i-1,i),shell(b[0],faces[i-1],faces[i])
            differences.append((coarse["T_K"]-refined["T_K"],coarse["u_cm_s"]-refined["u_cm_s"]))
        for col,unit in enumerate(("K","cm_s")):
            j = max(range(edge),key=lambda j:abs(differences[j][col]))
            row["peak_diff_"+unit] = differences[j][col]
            row["peak_"+unit+"_pc"] = x.initial["r"][j+1]/PC_CM
        history.append(row)
    out.mkdir()
    save(out/"paired.csv",history)
    if fine_step is not None:
        save(out/"fine-flow.csv",wave)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths",nargs=6,type=Path)
    parser.add_argument("--through",type=int)
    parser.add_argument("--follow",type=Path)
    parser.add_argument("--fine-step",type=int,help="Also check the fine replay up to this accepted step")
    args = parser.parse_args()
    compare(*args.paths,through=args.through,follow=args.follow,fine_step=args.fine_step)
