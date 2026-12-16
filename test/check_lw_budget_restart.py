"""Compare the continuous and split LW budget replays to native warm states."""
from pathlib import Path
import subprocess
import sys

from check_guarded_lw import contract, digest, native, rows


def verify(warm,out):
    root=Path(__file__).resolve().parents[1]
    whole=out/"all"
    energy=[0.]*100
    dose=0.
    for step,split,summary in zip(range(200,203),("start","second","third"),rows(whole/"budget.csv"),strict=True):
        part=out/split
        assert [summary]==list(rows(part/"budget.csv"))
        assert int(summary["step"])==step
        for r in rows(warm/"decisions.csv"):
            if int(r["step"])==step and r["accepted"]=="true":
                dose+=float(r["dose"])
        for r in rows(warm/"stage-energy.csv"):
            if int(r["step"])==step and r["accepted"]=="true":
                energy[int(r["k"])-1]+=float(r["increment"])
        assert dose==float(summary["dose"]) and max(energy)==float(summary["energy"])
        assert energy.index(max(energy))+1==int(summary["shell"])
        original=native(warm,step)
        expected=contract(warm,step,False)
        del expected["methods"]["native_lw_window.jl"],expected["trial"]["last_step"]
        expected["methods"]["lw_budget_restart.jl"]=digest(root/"scripts/lw_budget_restart.jl")
        expected["trial"]["lw_budget_source"]="offline-"+digest(Path(__file__).with_name("test_lw_budget_restart.jl"))
        expected["lw_budget"]=dict(step=step,dose=dose,energy=energy.copy())
        for path in (whole,part):
            assert contract(path,step,False)==expected
            assert native(path,step)==original
            name=f"checkpoint-{step}/stream.h5"
            for field in ("angular_sha256","bath","h","q","χ","step"):
                subprocess.run(["h5diff","-q",warm/name,path/name,field,field],check=True)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected WARM REPLAY")
    verify(*map(Path,sys.argv[1:]))
