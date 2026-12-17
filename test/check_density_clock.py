"""Bound central milestone timing differences between two archived log-grid runs."""
import csv
import math
from pathlib import Path
import sys
import tomllib

from check_native_cloud_lw import require
from cloud_chemistry import M_H
from cloud_prefix import clock, pinned_provenance, recorded_span, valid_advance, file_digest
from compare_cloud_states import read, checkpoint_config, check_enabled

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


def milestones(frames,config):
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
            for power in range(6,11):
                if power not in found and before<10**power<=density:
                    found[power] = (step,prior,stamp)
        else:
            require(density<1e6,"First bracket missing")
        previous=density,stamp
    require(len(found)==5,"Incomplete density interval")
    return found


def compare_phase(control,middle,ends):
    setup = lambda root: tomllib.loads((root/"config.toml").read_text())
    a,b = setup(control),setup(middle)
    check_enabled(a,b,"solver","correct_thermal_groups")
    require((control/"boundary.toml").read_bytes()==(middle/"boundary.toml").read_bytes(),
            "Boundary changed")
    old = milestones(checkpoints(control),a)
    new = milestones(checkpoints(ends/"initial",middle,ends/"final"),b)
    for power in sorted(old):
        sa,lo,hi = old[power]
        sb,start,end = new[power]
        yield dict(power=power,control_step=sa,trial_step=sb,
                   control_before_yr=math.fsum(lo)/YEAR,control_after_yr=math.fsum(hi)/YEAR,
                   trial_before_yr=math.fsum(start)/YEAR,trial_after_yr=math.fsum(end)/YEAR,
                   offset_min_yr=math.fsum((*start,-hi[0],-hi[1]))/YEAR,
                   offset_max_yr=math.fsum((*end,-lo[0],-lo[1]))/YEAR)


if __name__=="__main__":
    rows = list(compare_phase(*map(Path,sys.argv[1:])))
    out = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
