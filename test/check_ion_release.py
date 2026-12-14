"""Verify a controlled restart, every trial clock and chemistry sample, and equal-time work."""
from pathlib import Path
import subprocess
import sys

from check_cloud_helium import survey
from check_growth_window import trajectory
from check_radiation_trace import rows, save
from cloud_prefix import pinned_provenance
from compare_cloud_states import compare
from compare_projection_window import reference_window, summary


def cold_restart(trial,native):
    """The native Julia replay checks every complete state before logging."""
    warm = rows(trial/"sequence.csv")[1:]
    cold = rows(native/"sequence.csv")
    assert warm and rows(trial/"radiation.csv")[1:]==rows(native/"radiation.csv")
    for j,(a,b) in enumerate(zip(warm,cold,strict=True)):
        # No separate warmup goal. Only the first line transfer starts cold.
        assert a["goal"]=="2"
        expected = dict(a,goal="1")
        if j==0:
            expected["transfers"]=str(int(a["transfers"])+1)
            expected["reuses"]=str(int(a["reuses"])-1)
        assert b==expected, (a["step"],{k for k in b if b[k]!=expected[k]})


def check(root,prefix,trial,raw,start,stop,arm,out,native=None):
    assert arm in ("he","all") and 1<start<stop
    pinned_provenance(root,prefix/"prefix.sha256",range(start-1,stop+1))
    original = reference_window(prefix,start,stop)
    previous = rows(prefix/"solver.csv")[start-2]
    assert int(previous["step"])==start-1
    log,path = trajectory(root,trial,start-1,previous,original,warm=True)
    subprocess.run(["h5diff","-q",root/"ck"/f"ck_{start:09d}.h5",trial/f"trial-{start}.h5"],check=True)
    history = list(survey(root,prefix,raw,trial))
    ions = rows(trial/"ions.csv")
    for k,(r,h,i) in enumerate(zip(log,history,ions,strict=True),start):
        assert all(int(a["step"])==k for a in (r,h,i))
        assert i["arm"]==("control" if k==start else arm)
        assert all(i[s]==h[s] for s in ("Heplus","Hepp"))
        for key,val in i.items():
            if key.endswith("_calls"):
                assert int(val)>=0
                if k==start or (arm=="he" and key not in ("Hep_calls","Hepp_calls")):
                    assert int(val)==0
    assert any(int(i["Hep_calls"]) for i in ions)
    work = []
    for name,data in (("reference",original),(arm,log[1:])):
        total = summary(name,data)
        del total["wall_s"]
        work.append(total)
    assert work[0]["duration_s"]==work[1]["duration_s"]
    if native is not None:
        cold_restart(trial,native)
    fields = list(compare(root/"ck"/f"ck_{stop:09d}.h5",path))
    out.mkdir()
    for name,data in (("work",work),("profiles",fields),("history",history),("ions",ions)):
        save(out/(name+".csv"),data)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(*map(Path,sys.argv[1:5]),*map(int,sys.argv[5:7]),sys.argv[7],*map(Path,sys.argv[8:]))
