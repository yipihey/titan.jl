"""Verify ALI starting guesses and the coupled work at the original Run 97 clock."""
import json
import math
from pathlib import Path
import subprocess
import sys

from cloud_prefix import clock_after
from compare_cloud_states import compare, read
from compare_projection_window import records, save, summary
from refinement_cost import stamp

FIELDS = ("pops","Jbar","Lstar","β_eff","J_eff","Λ_net","Λ_coll","Λ_cont","luminosity")
MODES = ("lte","previous","saved","thin","local")


def checkpoint(root,n):
    return root/"ck"/f"ck_{n:09d}.h5"


def formal(row):
    assert 0<=float(row["max_dp"])<1e-12
    assert 1<=int(row["niters"])<=15 and int(row["formal"])==1+int(row["niters"])
    return int(row["formal"])


def frozen(root,folder,steps):
    fields = iter(records(folder/"fields.csv"))
    costs = iter(records(folder/"work.csv"))
    stage = {(int(r["step"]),r["stage"]):r for r in records(root/"h2_stages.csv")}
    for n in steps:
        cfg,t,st = read(checkpoint(root,n),precise=True)
        other,prev,old = read(checkpoint(root,n-1),precise=True)
        solver, = (r for r in records(root/"solver.csv") if int(r["step"])==n)
        assert cfg==other and old["r"]==st["r"]
        assert t==stamp(solver,"time")==clock_after(prev,float(solver["dt_s"]))
        for mode in MODES:
            r = next(costs)
            assert int(r["step"])==n and r["mode"]==mode
            assert float(r["central_K"])==st["T"][0] and float(r["time"])>0
            assert int(r["rays"])==len(st["T"])
            if mode=="lte":
                base = r
                assert r["escaped"]==stage[n,"endpoint"]["escaped_erg_s"]
            assert (r["bins"],r["rays"])==(base["bins"],base["rays"])
            delta = {}
            for name in FIELDS:
                f = next(fields)
                assert (int(f["step"]),f["mode"],f["field"])==(n,mode,name)
                scale,err = float(f["peak"]),float(f["delta"])
                assert 0<=scale<math.inf and 0<=err<math.inf
                if mode=="lte":
                    assert err==0 and f["identical"]=="true"
                if name=="pops":
                    assert scale==max(map(abs,st["h2_pops"]))
                if name=="luminosity":
                    assert abs(float(r["escaped"])-float(base["escaped"]))<=err
                delta[name]=err/scale if scale else None
            yield dict(run=root.name,step=n,mode=mode,T_K=st["T"][0],formal=formal(r),
                       seconds=r["time"],compile_s=r["compile_time"],**delta)
    assert next(costs,None) is next(fields,None) is None


def coupled(root,out):
    step = 347
    source = root/"r97"
    before,ref = checkpoint(source,step-1),checkpoint(source,step)
    old = read(before,precise=True)[1]
    row, = (r for r in records(source/"solver.csv") if int(r["step"])==step)
    work,profiles = [],[]
    for mode in ("compile","control","local","mid","both"):
        folder = root/"paired"/mode
        seq, = records(folder/"sequence.csv")
        cost, = records(folder/"cost.csv")
        rad, = records(folder/"radiation.csv")
        assert all(int(r["step"])==step for r in (seq,cost,rad))
        assert seq["dt_s"]==row["dt_s"]==rad["dt_s"]
        assert stamp(seq,"time")==stamp(row,"time")==clock_after(old,float(seq["dt_s"]))
        assert int(seq["rejected_newton"])==int(seq["rejected_error"])==0
        assert 0<=float(seq["err_est"])<=1.2
        end = folder/f"trial-{step}.h5"
        trial = read(end,precise=True)[2]
        assert float(seq["centre_K"])==trial["T"][0]
        assert float(seq["centre_xH2"])==trial["x_chem_2"][0]
        if mode in ("compile","control"):
            subprocess.run(["h5diff","-q",ref,end],check=True)
            assert seq["gmres"]==row["gmres"] and seq["accepted_newton"]==row["newton"]
            assert seq["err_est"]==row["error_estimate"]
        else:
            for diff in compare(ref,end,midpoint_secant=mode in ("mid","both")):
                profiles.append(dict(case=mode,**diff))
        calls = list(records(folder/"calls.csv"))
        assert len(calls)==int(seq["transfers"]) and int(seq["reuses"])==0
        warm = sum(c["warm"]=="true" for c in calls)
        assert (warm>0)==(mode in ("local","both"))
        assert calls[0]["warm"]==calls[-1]["warm"]=="false"
        assert all(c["warm"] in ("false","true") and int(c["rays"])==len(trial["T"]) for c in calls)
        totals = summary(mode,[dict(seq,mode="trbdf2",absolute_erg=rad["absolute_erg"],wall_s=cost["wall_s"])])
        work.append(dict(**totals,newton=int(seq["accepted_newton"]),formal=sum(map(formal,calls)),
                         warm=warm,allocated=int(cost["bytes"]),compile_s=cost["compile_s"]))
    save(out/"coupled.csv",work)
    save(out/"profiles.csv",profiles)


def verify(root,out):
    out.mkdir()
    data = []
    for label,sha,folder,steps in (
        ("r97","829094450a96063e1a686579ca0192a8c74091a2","full",[347,365,245,73,312]),
        ("r96","6607545c565d626c57a2536a90d3b4e5048c1388","hot",[493,584,597,819])):
        src = root/label
        assert json.loads((src/"provenance.json").read_text())["git"]==sha
        assert not (src/"changes.patch").stat().st_size
        data.extend(frozen(src,root/folder,steps))
    save(out/"frozen.csv",data)
    coupled(root,out)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    verify(*map(Path,sys.argv[1:]))
