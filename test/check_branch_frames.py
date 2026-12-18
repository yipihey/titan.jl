"""Check a mobile follow session against native checkpoints, including the restart join."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import tomllib

from check_managed_trial import handoff
from cloud_prefix import clock, file_digest
from cloud_spectrum import check, checkpoint
from compare_cloud_forces import snapshot, check_gravity
from compare_cloud_states import read
from compare_line_profiles import endpoint


def verify(parent,branch,transcript):
    start,_ = handoff(parent,branch)
    provenance = file_digest(branch/"provenance.json")
    halo = tomllib.loads((branch/"boundary.toml").read_text()).get("ext_halo")
    _,epoch,state = read(checkpoint(branch,start),precise=True)
    anchor = start,epoch
    data = [json.loads(line) for line in transcript.read_text().splitlines()]
    check(len(data)>=2,"Expected live updates")
    previous = start-1
    prefix = sha256()
    with (branch/"export/frames.f32").open("rb") as raw:
        for frame in data:
            step = frame["step"]
            check(frame["id"]==data[0]["id"] and frame["provenance"]==provenance and step>previous,
                  "Run or step changed unexpectedly")
            check(frame["index"]==step-start==frame["count"]-1 and
                  frame["bytes"]==frame["count"]*frame["fields"]*4*len(state["T"])>0,
                  "Expected one full frame per step")
            check(frame["reused"]==raw.tell(),"Did not reuse the previous frame prefix")
            prefix.update(raw.read(frame["bytes"]-raw.tell()))
            check(raw.tell()==frame["bytes"] and prefix.hexdigest()==frame["sha256"],
                  "Observed profile data changed")
            snap = snapshot(branch,step,anchor=anchor)
            check(clock(checkpoint(branch,step),precise=True)==
                  (step,snap.time,frame["dt_s"],snap.time_lo),"Different step, duration or clock")
            check(snap.state["T"][0]==frame["T_c"],"Different central temperature")
            check_gravity(snap,halo)
            # Exhaust the iterator to check the outer luminosity and shell contributions.
            shells = list(endpoint(branch,step,snap,integrals=True))
            check(len(shells)==len(snap.mass),"Incomplete profile")
            previous=step
            print(step,len(shells),frame["bytes"],frame["reused"],frame["transferred"])


if __name__=="__main__":
    verify(*map(Path,sys.argv[1:]))
