"""Compare the first z=19 interval after the production-direction fix."""
import json
from pathlib import Path
import subprocess
import sys
import tomllib

from check_cloud_startup import interval_totals
from check_ion_line import profiles
from check_radiation_trace import rows,save
from cloud_line_work import work
from cloud_prefix import pinned_provenance
from compare_cloud_states import checkpoint_config,read
from refinement_cost import stamp


def check(control,base,run,trial,out,*,first_change=False):
    log=rows(trial/"solver.csv")
    count=len(log)
    assert count>0
    for root,p in ((control,base),(run,trial)):
        pinned_provenance(root,p/"prefix.sha256",range(count+1))
    prev,current=(json.loads((root/"provenance.json").read_bytes()) for root in (control,run))
    assert prev["git"].startswith("f9eb08e3") and current["git"].startswith("7dafa1ed")
    assert prev["threads"]==current["threads"] and prev["patch_sha256"]==current["patch_sha256"]
    assert prev["files"].keys()==current["files"].keys()
    assert {k for k,v in prev["files"].items() if current["files"][k]!=v}=={
        "bin/titan","scripts/experiment.jl","src/Config.jl","src/solver/ActiveSet.jl","src/solver/H2Coupling.jl"}
    args=current["args"][:-1]
    i=args.index("--h2-iteration")
    assert args[i:i+2]==["--h2-iteration","secant"] and args[:i]+args[i+2:]==prev["args"][:-1]
    for key in ("Manifest.toml","boundary.toml"):
        assert (control/key).read_bytes()==(run/key).read_bytes()
    cfg=tomllib.loads((control/"config.toml").read_text())
    cfg["solver"]["h2_iteration"]="secant"
    assert cfg==tomllib.loads((run/"config.toml").read_text())
    diag=rows(trial/"diagnostics.csv")
    assert len(diag)==count+1
    # Require exact startup. A separate first-change test may compare
    # one differing endpoint, still at the identical two-part clock.
    for k in range(count+1-int(first_change)):
        name=f"ck_{k:09d}.h5"
        for group in ("/state","/meta"):
            subprocess.run(["h5diff","-q",control/"ck"/name,run/"ck"/name,group,group],check=True)
    results=[]
    for k in (0,count):
        name=f"ck_{k:09d}.h5"
        original,t,x=read(control/"ck"/name,precise=True)
        changed,u,y=read(run/"ck"/name,precise=True)
        a=checkpoint_config(original)
        a["solver"]["h2_iteration"]="secant"
        assert a==checkpoint_config(changed) and t==u==stamp(diag[k],"time")
        if k==0:
            assert x==y
        elif first_change:
            assert x!=y
        results.extend(profiles(str(k),t,x,y))
    totals=list(interval_totals(base,trial,diag,count))
    stages=rows(trial/"h2_stages.csv")
    assert len(stages)==2*count
    checks=[]
    for j,(s,w) in enumerate(zip(log,work(trial,1,count),strict=True)):
        assert s["mode"]=="trbdf2" and w["extra_calls"]==0
        pair=stages[2*j:2*j+2]
        for r in pair:
            assert all(0<=float(r[k])<=cfg["solver"]["h2_coupling_tol"] for k in ("relative","thermal"))
            assert 1<=int(r["thermal_zone"])<=int(float(diag[j+1]["nz"]))
            # At least two formal solves precede a prediction and the
            # last predicted field must be followed by a fresh check.
            assert 0<=int(r["predictions"])<=max(0,int(r["solves"])-3)
        for key in ("gmres","newton"):
            assert sum(int(r[key]) for r in pair)==int(s[key])
        checks.append(dict(step=j+1,solves=w["gas_solves"],transfers=w["transfers"],
            predictions=sum(int(r["predictions"]) for r in pair),relative=w["relative"],thermal=w["thermal"]))
    out.mkdir()
    for name,data in (("states",results),("paired",totals),("closure",checks)):
        save(out/f"{name}.csv",data)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<6 or sys.argv[6:] not in ([],["--first-change"]):
        raise RuntimeError("Expected BASE BASE_PREFIX TRIAL TRIAL_PREFIX OUT [--first-change] with assertions")
    check(*map(Path,sys.argv[1:6]),first_change=len(sys.argv)>6)
