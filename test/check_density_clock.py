"""Compare central density crossings in archived runs or live timestep refinements."""
import csv
import json
import math
from pathlib import Path
import sys
import tomllib

from check_native_cloud_lw import require
from cloud_chemistry import M_H
from cloud_prefix import clock, pinned_provenance, recorded_span, valid_advance, file_digest
from compare_cloud_states import read, checkpoint_config, check_enabled, check_control

YEAR = 31557600.


def checkpoints(*roots):
    result = {}
    provenance = None
    for root in roots:
        first,last = recorded_span(root/"pin",1)
        span = range(first,last+1)
        digest = pinned_provenance(root,root/"pin/prefix.sha256",span)
        if result:
            require(first==max(result) and provenance==digest,"Nonconsecutive slices")
        provenance = digest
        for i in span:
            path = root/"ck"/f"ck_{i:09d}.h5"
            if i in result:
                require(file_digest(path)==file_digest(result[i]),"Changed shared endpoint")
            result[i] = path
    return result


def milestones(frames,config,powers=range(6,11)):
    """Use exactly the reference hydrogen density of scripts/milestones.jl."""
    previous = None
    found = {}
    for step,path in frames.items():
        raw,stamp,state = read(path,precise=True)
        n,t,dt,lo = clock(path,precise=True)
        require(n==step and stamp==(t,lo) and checkpoint_config(raw)==config,"Changed snapshot")
        density = state["rho"][0]*config["microphysics"]["x_primordial"]/M_H
        if previous is not None:
            before,prior = previous
            require(valid_advance(prior,stamp,dt),"Broken elapsed time")
            for power in powers:
                if power not in found and before<10**power<=density:
                    found[power] = (step,prior,stamp)
        else:
            require(density<1e6,"First bracket missing")
        previous=density,stamp
    require(set(found)==set(powers),"Incomplete density interval")
    return found


def compare_phase(control,middle,ends):
    setup = lambda root: tomllib.loads((root/"config.toml").read_text())
    a,b = setup(control),setup(middle)
    check_enabled(a,b,"solver","correct_thermal_groups")
    require((control/"boundary.toml").read_bytes()==(middle/"boundary.toml").read_bytes(),
            "Boundary changed")
    old = milestones(checkpoints(control),a)
    new = milestones(checkpoints(ends/"initial",middle,ends/"final"),b)
    yield from offsets(old,new)


def refinement(control,trial,last):
    """Check a live, immutable prefix ending at an already written milestone."""
    require(last>=6,"Expected an integer power of ten at least 6")
    powers=range(6,last+1)
    configs=[tomllib.loads((p/"config.toml").read_text()) for p in (control,trial)]
    check_control(*configs)
    def inputs(root,config):
        data=json.loads((root/"provenance.json").read_text())
        args=data["args"]
        for key in ("--out","--rtol"):
            require(args.count(key)==1,"Expected one "+key)
            index=args.index(key)+1
            if key=="--rtol":
                require(float(args[index])==config["solver"]["dterr_rtol"],"Wrong time target")
            args[index]=None
        return data
    require(inputs(control,configs[0])==inputs(trial,configs[1]),"Run provenance differs")
    require((control/"boundary.toml").read_bytes()==(trial/"boundary.toml").read_bytes(),
            "Boundary changed")
    def brackets(root,config):
        recorded={p:root/"milestones"/f"primordial_nH_1e{p}.h5" for p in powers}
        stop=clock(recorded[last],precise=True)[0]
        frames={i:root/"ck"/f"ck_{i:09d}.h5" for i in range(stop+1)}
        found=milestones(frames,config,powers)
        for p,(i,_,_) in found.items():
            require(file_digest(frames[i])==file_digest(recorded[p]),"Milestone differs")
        return found
    _,t,a=read(control/"ck/ck_000000000.h5",precise=True)
    _,s,b=read(trial/"ck/ck_000000000.h5",precise=True)
    require(t==s and a==b,"Initial states differ")
    yield from offsets(brackets(control,configs[0]),brackets(trial,configs[1]))


def offsets(old,new):
    require(old.keys()==new.keys(),"Different density coverage")
    for power in sorted(old):
        sa,lo,hi = old[power]
        sb,start,end = new[power]
        yield dict(power=power,control_step=sa,trial_step=sb,
                   control_before_yr=math.fsum(lo)/YEAR,control_after_yr=math.fsum(hi)/YEAR,
                   trial_before_yr=math.fsum(start)/YEAR,trial_after_yr=math.fsum(end)/YEAR,
                   offset_min_yr=math.fsum((*start,-hi[0],-hi[1]))/YEAR,
                   offset_max_yr=math.fsum((*end,-lo[0],-lo[1]))/YEAR)


if __name__=="__main__":
    if sys.argv[1:2]==["--refine-time"]:
        _,_,control,trial,last=sys.argv
        rows=list(refinement(Path(control),Path(trial),int(last)))
    else:
        rows = list(compare_phase(*map(Path,sys.argv[1:])))
    out = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
