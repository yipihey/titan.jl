"""Verify freshly advanced LW states against uninterrupted and archived steps."""
from pathlib import Path
import re
import subprocess
import sys

from check_guarded_lw import contract, digest, native, rows, save

SCRIPT=Path(__file__).resolve().parents[1]/"scripts/lw_budget_restart.jl"


def accumulated(warm,step,*,prior=None):
    # Independently reconstruct the budget to the accepted clock,
    # including the history before the second process started.
    energy=[0.]*100 if prior is None else list(prior["energy"])
    dose=0. if prior is None else prior["dose"]
    assert prior is None or prior["step"]<step
    for r in rows(warm/"decisions.csv"):
        if int(r["step"])<=step and r["accepted"]=="true":
            dose+=float(r["dose"])
    for r in rows(warm/"stage-energy.csv"):
        if int(r["step"])<=step and r["accepted"]=="true":
            energy[int(r["k"])-1]+=float(r["increment"])
    return dict(step=step,dose=dose,energy=energy)


def expected(warm,step):
    c=contract(warm,step,False)
    del c["methods"]["native_lw_window.jl"],c["trial"]["last_step"]
    c["methods"][SCRIPT.name]=digest(SCRIPT)
    c["trial"]["lw_budget_source"]="integrated"
    c["lw_budget"]=accumulated(warm,step)
    return c


def logs(run,first,last):
    # Solve labels restart at one. Align by accepted step and sequence
    # within it, including every initial guess and post-Newton check.
    ids={int(r["solve"]):int(r["step"]) for r in rows(run/"material.csv")}
    assert list(ids)==list(range(1,len(ids)+1))
    offset=sum(n<first for n in ids.values())
    result={}
    for path in run.rglob("*.csv"):
        if path.stem in ("cost","writes"):
            continue
        key=str(path.relative_to(run))
        match=re.match(r"^(initial|check)-(\d+)/",key)
        if match:
            k=int(match[2])
            if not first<=ids[k]<=last:
                continue
            key=f"{match[1]}-{k-offset}/{path.name}"
        table=[]
        for row in rows(path):
            n=int(row["step"])
            if not first<=n<=last:
                continue
            if "solve" in row:
                k=int(row["solve"])
                assert ids[k]==n
                row["solve"]=str(k-offset)
            if path.name=="restart.csv":
                # Different contract length changes compressed bundle size.
                assert int(row.pop("bytes"))==(run/f"checkpoint-{n}/stream.h5").stat().st_size
            table.append(row)
        assert key not in result and table,key
        result[key]=table
    return result


def compare(warm,run,first,last):
    a=logs(warm,first,last)
    b=logs(run,first,last)
    assert a.keys()==b.keys()
    # The same H₂ evaluations are requested. Only the first call of
    # a new process loses the preceding step's exact cache hit.
    if run.name=="resume":
        start=a["restart.csv"][0]
        assert int(start["step"])==201 and int(start["reuses"])==1
        start["transfers"]=str(int(start["transfers"])+1)
        start["reuses"]="0"
    for name in a:
        assert a[name]==b[name],name
    for step,record,clock in zip(range(first,last+1),b["restart.csv"],b["steps.csv"],strict=True):
        assert step==int(record["step"])==int(clock["step"])
        c=expected(warm,step)
        assert contract(run,step,False)==c
        assert native(warm,step)==native(run,step)
        name=f"checkpoint-{step}/stream.h5"
        for key in ("angular_sha256","bath","h","q","χ","step"):
            subprocess.run(["h5diff","-q",warm/name,run/name,key,key],check=True)
        subprocess.run(["h5diff","-q",warm/f"step-{step}.h5",run/f"step-{step}.h5"],check=True)
        fields=c["lw_budget"]
        yield dict(leg=run.name,step=step,time=clock["time"],lo=clock["time_lo"],dt=clock["dt"],
                   newton=clock["niters"],gmres=clock["gmres"],calls=clock["calls"],
                   transfers=record["transfers"],reuses=record["reuses"],
                   blocks=sum(int(r["step"])==step for v in b if v.endswith("block.csv") for r in b[v]),
                   dose=fields["dose"],energy=max(fields["energy"]),angular=record["angular"])


def check(warm,root,last):
    whole=root/"whole"
    result=list(compare(warm,whole,200,last))
    if last>200:
        resume=root/"resume"
        assert (root/"parent.sha256").read_text().strip()==digest(whole/"checkpoint-200/stream.h5")
        result.extend(compare(warm,resume,201,last))
    save(root/f"confirmed-{last}.csv",result)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected WARM LIVE LAST")
    check(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
