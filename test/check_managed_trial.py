"""Compare two solver versions on a single managed, fixed-grid cloud.

The experiment must branch directly from an original run with every
checkpoint and frame retained. An exact shared time is required for the
budget and full-state comparison. Only the separate end-of-overlap
diagnostics permit interpolation.
"""
import argparse
from hashlib import sha256
import json
from math import fsum
from pathlib import Path
from shutil import copyfile
import subprocess
import tomllib

from check_atomic_interval import rates
from check_thermal_grid import lw_history, profiles
from cloud_common_time import bracket, clock, enclosed_mass, history, sample, time, work
from cloud_prefix import file_digest, pinned_provenance, recorded_span
from cloud_slice import _copy_interval, archive
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import records, reference_window, save, summary


def handoff(parent,trial):
    a,b = (json.loads((r/"provenance.json").read_bytes()) for r in (parent,trial))
    check(a["args"][:2]==["run","z19"] and b["args"][0]=="branch" and
          b["parent_provenance_sha256"]==file_digest(parent/"provenance.json"),
          "Wrong branch origin")
    check(a["git"]!=b["git"] and a["patch_sha256"]==b["patch_sha256"]==sha256(b"").hexdigest(),
          "Expected two distinct clean solver revisions")
    check(a["julia"]==b["julia"] and a["threads"]==b["threads"],"Changed runtime")
    for name in ("config.toml","boundary.toml","Manifest.toml"):
        check(file_digest(parent/name)==file_digest(trial/name),"Changed "+name)
    changed = sorted(k for k in a["files"].keys()|b["files"].keys()
                     if a["files"].get(k)!=b["files"].get(k))
    check(changed and all(k.startswith("src/") for k in changed),"Expected only solver changes")
    record = b["parent"]
    step = record["step"]
    start = checkpoint(parent,step)
    check(record["file"]==start.name and record["sha256"]==file_digest(start),
          "Parent checkpoint changed")
    # The two HDF5 layouts may differ. Include all attributes and every
    # dataset, even angular histories and controller memory.
    subprocess.run(["h5diff","-q",start,checkpoint(trial,step)],check=True)
    return step,changed


def capture(parent,trial,stop,trial_stop,dest):
    first,_ = handoff(parent,trial)
    for name in ("boundary.toml","config.toml",f"ck/ck_{first:09d}.h5"):
        check(file_digest(parent/name)==file_digest(trial/"parent"/name),"Wrong pinned "+name)
    dest.mkdir()
    archive(parent,first,stop,dest/"parent")
    _copy_interval(trial,first,trial_stop,dest/"trial",first,parent)
    # Retain the original, byte-for-byte restart pointer separately from
    # the later control states. Neither slice is a writable run directory.
    copyfile(trial/"parent/latest.toml",dest/"handoff.toml")


def targets(a,b):
    """Use both clock words and never round to select a common step."""
    check(time(a[0])==time(b[0]),"Different initial clocks")
    common = {time(r) for r in a[1:]} & {time(r) for r in b[1:]}
    check(common,"No common post-branch clock for a matched budget")
    return max(common),min(time(a[-1]),time(b[-1]))


def stage_work(row,stages):
    """Separate repeated gas solves at a held field from H₂ refreshes.

    With plain secant, each stage requests the initial field. Every later
    request follows a gas solve that passed the held-field check. An
    iteration that continues before that request retains the field.
    Solver counters include rejected attempts but stage records do not.
    """
    solves = sum(int(s["solves"]) for s in stages)
    requests = int(row["h2_transfers"])+int(row["h2_reuses"])
    extra = int(row["newton"])-sum(int(s["newton"]) for s in stages)
    check(extra>=0,"More retained Newton iterations than in the accepted attempt")
    # A discarded endpoint can spend requests even without reducing dt.
    # Charging all requests to the accepted stages gives a lower bound.
    check(requests>=2*len(stages),"Inconsistent transfer accounting")
    repeats = max(0,solves+len(stages)-requests)
    return dict(retained_solves=solves,field_requests=requests,held_repeats_min=repeats,
                other_newton=extra,other_gmres=int(row["gmres"])-row["accepted"])


def step_rows(name,pin,origin,log):
    stages = {r["step"]:[] for r in log}
    for stage in records(pin/"h2_stages.csv"):
        stages[stage["step"]].append(stage)
    for c,r in zip(log,records(pin/"radiation_budget.csv"),strict=True):
        check(c["step"]==r["step"] and c["dt_s"]==r["dt_s"],"Unpaired radiation record")
        yield dict(path=name,**c,elapsed_s=float(time(c)-origin),
                   **stage_work(c,stages[c["step"]]),
                   signed_rad_erg=r["signed_erg"],absolute_rad_erg=r["absolute_erg"],
                   peak_relative=r["relative"],peak_shell=r["shell"],peak_group=r["group"])


def report(root,out):
    paths = {k:root/k for k in ("parent","trial")}
    start,changed = handoff(*paths.values())
    record = json.loads((paths["trial"]/"provenance.json").read_text())["parent"]
    seed = tomllib.loads((root/"handoff.toml").read_text())
    check(seed=={k:v for k,v in record.items() if k!="path"} and
          all(seed[k]==file_digest(paths["parent"]/(k+".toml")) for k in ("config","boundary")),
          "Changed restart pointer")
    solver = tomllib.loads((paths["parent"]/"config.toml").read_text())["solver"]
    check(solver["h2_iteration"]=="secant","Need ordinary H₂ secant for stage accounting")
    runs = {}
    for name,path in paths.items():
        pin = path/"pin"
        first,last = recorded_span(pin,1)
        check(first==start,"Wrong initial step")
        pinned_provenance(path,pin/"prefix.sha256",range(first,last+1))
        runs[name] = history(pin)
    exact,end = targets(*(s for s,c in runs.values()))
    origin = time(runs["parent"][0][0])
    _,_,initial = read(checkpoint(paths["parent"],start),precise=True)
    initial_mass = enclosed_mass(initial)
    duration = float(exact-origin)
    endpoints,effort,costs,steps,clocks,radial,lw = {},[],[],[],[],[],[]
    for name,(states,log) in runs.items():
        path = paths[name]
        pin = path/"pin"
        n = bracket(states,exact)[1]
        last = start+len(log)
        endpoints[name] = checkpoint(path,start+n)
        ledger = reference_window(pin,start,last,slice_clock=clock(states[0]))
        lw.extend(lw_history(path,name,ledger,start=checkpoint(path,start)))
        budget = summary(name,ledger[:n])
        check(budget["duration_s"]==duration,"Different durations")
        rows = list(step_rows(name,pin,origin,log))
        for row,c in zip(ledger,rows,strict=True):
            check(row["step"]==c["step"] and row["dt_s"]==c["dt_s"],"Unpaired energy record")
        steps.extend(rows)
        effort.append(dict(**budget,last=start+n,
                           signed_rad_erg=fsum(float(r["signed_rad_erg"]) for r in rows[:n]),
                           attempt_newton=sum(int(c["newton"]) for c in log[:n]),
                           retained_gmres=sum(c["accepted"] for c in log[:n])))
        # Cover the same physical time without treating interpolated
        # observables as evolved states or prorating a rejected attempt.
        hi = bracket(states,end)[1]
        costs.append(dict(**work(name,"overlap",states,log,0,hi),
                          overrun_s=float(time(states[hi])-end)))
        info,shells,masses = sample(path,states,end,initial["r"])
        clocks.append(dict(path=name,elapsed_s=float(end-origin),**info))
        for s,m0,m in zip(shells,initial_mass,masses,strict=True):
            radial.append(dict(path=name,**s,gain_msun=float(m-m0),
                               mdot_msun_yr=float((m-m0)*31557600/(end-origin))))
    out.mkdir()
    (out/"changes.txt").write_text("\n".join(changed)+"\n")
    for table,data in (("budget",effort),("steps",steps),("cost",costs),("overlap",clocks),("lw",lw),
                       ("shells",radial),("profiles",profiles(*endpoints.values())),
                       ("rates",rates(paths["parent"],initial,endpoints,duration))):
        save(out/(table+".csv"),data)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command",required=True)
    copy = sub.add_parser("capture")
    copy.add_argument("parent",type=Path)
    copy.add_argument("trial",type=Path)
    copy.add_argument("stop",type=int)
    copy.add_argument("trial_stop",type=int)
    copy.add_argument("dest",type=Path)
    verify = sub.add_parser("report")
    verify.add_argument("root",type=Path)
    verify.add_argument("out",type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    if args.command=="capture":
        capture(args.parent,args.trial,args.stop,args.trial_stop,args.dest)
    else:
        report(args.root,args.out)
