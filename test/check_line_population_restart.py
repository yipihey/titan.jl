"""Audit both clock words, thermodynamic state, solver settings and restart cost."""
import math
from pathlib import Path
import re
import subprocess
import sys

from check_line_population import checkpoint, formal
from cloud_prefix import attributes, clock_after
from compare_cloud_states import checkpoint_config, compare, differences, read
from compare_projection_window import records, save, summary
from refinement_cost import counts, stamp


def history(path):
    raw = subprocess.check_output(["h5dump","-y","-m","%.17g","-d","/state/ir_history",path],text=True)
    block, = re.findall(r"DATA \{\n(.*?)\n\s*\}",raw,re.S)
    values = list(map(float,block.split(",")))
    assert values and all(map(math.isfinite,values))
    return values


def cross_build(ref,trial):
    subprocess.run(["h5diff","-q",ref,trial,"/meta","/meta"],check=True)
    yield from compare(ref,trial)
    time = read(ref,precise=True)[1][0]
    yield differences(time,"ir_history",history(ref),history(trial))
    errors = [list(map(float,attributes(p,"/controller/err_prev"))) for p in (ref,trial)]
    yield differences(time,"err_prev",*errors)


def trajectory(root):
    # Includes both acceleration options and the change of thermal recovery.
    for n in (347,348):
        ref = checkpoint(root/"r97",n)
        trial = root/f"confirmed/straight/trial-{n}.h5"
        raw,t,a = read(ref,precise=True)
        other,clock,b = read(trial,precise=True)
        cfg = checkpoint_config(raw)
        assert cfg["solver"]["h2_iteration"]=="secant" and "h2_local_start" not in cfg["solver"]
        cfg["solver"].update(h2_iteration="midpoint_secant",h2_local_start=True)
        assert cfg==checkpoint_config(other) and clock==t and a["r"]==b["r"]
        assert a.keys()==b.keys()
        for name in a:
            low = (a["ir_lo"],b["ir_lo"]) if name in ("E","E_1") else None
            yield dict(step=n,**differences(t[0],name,a[name],b[name],low))


def audit(root):
    ref = root/"r97"
    original = checkpoint(ref,346)
    run = root/"confirmed"
    prototype = run/"prototype/both/trial-347.h5"
    cont = run/"straight"
    split = run/"restart"
    cfg = checkpoint_config(read(original,precise=True)[0])
    assert cfg["solver"]["h2_iteration"]=="secant" and "h2_local_start" not in cfg["solver"]
    cfg["solver"]["h2_iteration"]="midpoint_secant"
    assert checkpoint_config(read(prototype,precise=True)[0])==cfg
    # Hold the build fixed to isolate the effect of thermal recovery.
    # Compare different builds separately below, including the controller.
    subprocess.run(["h5diff","-q",prototype,run/"original/both/trial-347.h5"],check=True)
    subprocess.run(["h5diff","-q",root/"paired/both/trial-347.h5",
                    root/"cached/both/trial-347.h5"],check=True)
    for case in ("prototype","original"):
        folder = run/case/"both"
        seq, = records(folder/"sequence.csv")
        calls = list(records(folder/"calls.csv"))
        assert len(calls)==int(seq["transfers"])
        assert calls[0]["warm"]==calls[-1]["warm"]=="false"
        assert any(c["warm"]=="true" for c in calls)
        print(case,len(calls),"transfers",sum(map(formal,calls)),"sweeps")
    cfg["solver"]["h2_local_start"]=True
    subprocess.run(["h5diff","-q",root/"integrated/straight/trial-347.h5",
                    cont/"trial-347.h5"],check=True)
    # Recheck the saved data from the comparison with a captured variable.
    for path in ("straight/trial-347.h5","straight/trial-348.h5",
                 "restart/trial-348.h5","prototype/both/trial-347.h5"):
        subprocess.run(["h5diff","-q",root/"captured"/path,run/path],check=True)
    for group in ("/state","/meta","/controller"):
        subprocess.run(["h5diff","-q",prototype,cont/"trial-347.h5",group,group],check=True)
    subprocess.run(["h5diff","-q",cont/"trial-348.h5",split/"trial-348.h5"],check=True)
    for folder,start,steps in ((cont,original,[347,348]),(split,cont/"trial-347.h5",[348])):
        _,t,old = read(start,precise=True)
        previous = counts(start)
        tables = [records(folder/(name+".csv")) for name in ("sequence","cost","radiation")]
        for n,s,c,r in zip(steps,*tables,strict=True):
            path = folder/f"trial-{n}.h5"
            raw,now,st = read(path,precise=True)
            assert all(int(row["step"])==n for row in (s,c,r))
            assert checkpoint_config(raw)==cfg and st["r"]==old["r"]
            assert now==stamp(s,"time")==clock_after(t,float(s["dt_s"]))
            assert now==read(checkpoint(ref,n),precise=True)[1]
            assert s["dt_s"]==r["dt_s"] and 0<=float(s["err_est"])<=1.2
            assert float(s["err_est"])==float(attributes(path,"/controller/err_prev")[0])
            assert st["T"][0]==float(s["centre_K"]) and st["x_chem_2"][0]==float(s["centre_xH2"])
            current = counts(path)
            if n==348:
                if folder==cont:
                    live = s
                else:
                    for key in live.keys()-{"goal","reuses","transfers"}:
                        assert s[key]==live[key],key
                    assert int(s["transfers"])+int(s["reuses"])==int(live["transfers"])+int(live["reuses"])
            assert tuple(a-b for a,b in zip(current,previous,strict=True))==(
                1,int(s["rejected_newton"]),int(s["rejected_error"]))
            t,previous = now,current
            costs = summary(folder.name,[dict(s,mode="trbdf2",absolute_erg=r["absolute_erg"],wall_s=c["wall_s"])])
            yield dict(step=n,newton=s["accepted_newton"],**costs,compile_s=c["compile_s"],bytes=c["bytes"])


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    root,out = map(Path,sys.argv[1:])
    out.mkdir()
    save(out/"restart.csv",audit(root))
    save(out/"trajectory.csv",trajectory(root))
    save(out/"cross_build.csv",cross_build(root/"paired/both/trial-347.h5",
                                         root/"confirmed/prototype/both/trial-347.h5"))
