"""Check physical identity of both 71-shell clouds up to the 3 Myr checkpoint."""
from pathlib import Path
import subprocess
import sys

from check_native_cloud_lw import read, require
from cloud_prefix import continuation_step
from compare_cloud_states import compare


def check(archive, matched):
    previous = None
    for name, start, stop in (("z71",0,34), ("z71-1M",34,52), ("z71-3M",52,65)):
        reference, trial = archive/name, matched/name
        if previous:
            require(continuation_step(previous,trial)==start,"Different parent")
        previous = trial
        for file in ("boundary.toml","diagnostics.csv","export/frames.f32","h2_stages.csv",
                     "conservation.csv","radiation_budget.csv","radiation_midpoints.csv"):
            require((reference/file).read_bytes()==(trial/file).read_bytes(), f"{name} differed in {file}")
        for i,a,b in zip(range(start+1,stop+1),read(reference/"solver.csv"),read(trial/"solver.csv"),strict=True):
            del a["wall_s"],b["wall_s"]
            require(int(a["step"])==i and a==b,f"Solver decisions at {i}")
        for i in range(start,stop+1):
            ck = f"ck/ck_{i:09d}.h5"
            for group in ("state","controller","meta"):
                subprocess.run(["h5diff","-q",reference/ck,trial/ck,"/"+group],check=True)
        require(all(r["changed"]==0 for r in compare(reference/ck,trial/ck,matched_ir=True)),
                "Different fields or parameters")
        print(name,start,stop,"exact states, solver decisions, profiles and budgets")


if __name__ == "__main__":
    check(*map(Path,sys.argv[1:]))
