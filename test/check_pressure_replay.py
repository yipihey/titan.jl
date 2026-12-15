"""Compare fixed-clock pressure sensitivity replays, with independent HDF5 checks."""
import math
from fractions import Fraction
from pathlib import Path
import subprocess
import sys
import tomllib

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_boundary_work import records
from cloud_prefix import attributes, clock, clock_after, file_digest, pinned_provenance
from compare_cloud_states import read
from compare_projection_window import save
from refinement_cost import counts, check_proposals, stamp, interval
from refinement_face import checked_stages
from refinement_faces import transport
from refinement_heat import validate_pass
from check_branch_capacity import check_history

ARMS=("control","response","ambient","both")
ARCHIVE=Path(__file__).resolve().parents[1]/"docs/verification/z19-ion-secant/199/cold/pressure"


def thermal_residual(rows,k,n,seq,nz,face,dt):
    """Sum absolute stage contributions before any cancellation."""
    pair=[]
    weight=1/math.sqrt(2)
    for shell in range(1,nz+1):
        r=next(rows)
        assert tuple(int(r[key]) for key in ("step","bins","seq","k"))==(k,n,seq,shell)
        tr,bdf=float(r["tr"]),float(r["bdf"])
        assert math.isfinite(tr) and math.isfinite(bdf)
        if shell in (face,face+1):
            pair.append(dt*(weight*abs(tr)+(1-weight)*abs(bdf)))
    return pair


def verify_level(root,folder,arm,k,face,n,summary,sub,rows,thermal):
    prior=root/"ck"/f"ck_{k-1:09d}.h5"
    original=root/"ck"/f"ck_{k:09d}.h5"
    cfg,start,initial=read(prior,precise=True)
    step,end,dt,tail=clock(original,precise=True)
    assert step==k and clock_after(start,dt)==(end,tail)
    if summary is None:
        assert arm=="both" and n==1 and len(sub)==6
        trial=folder/f"bins-1-step-{len(sub)}-end.h5"
        time=start
        for row in sub:
            assert int(row["bin"])==1 and stamp(row,"from")==time
            time=clock_after(time,float(row["dt_used"]))
            assert time==stamp(row,"time") and time<stamp(row,"target")==(end,tail)
        # Even ten consecutive steps at maximum TR-BDF2 controller
        # growth cannot finish within the original 16-step work limit.
        best=float(sub[-1]["next_s"])*sum(1.5**i for i in range(16-len(sub)))
        assert clock_after(time,best)<(end,tail)
        end,tail=time
    else:
        trial=folder/f"bins-{n}.h5"
        assert len(sub)==int(summary["accepted"])
        assert int(summary["step"])==k and stamp(summary,"time")==(end,tail)
        interval(sub,start[0],end,n,tails=(start[1],tail),free_dt=dt)
    a,rn,re=(x-y for x,y in zip(counts(trial),counts(prior)))
    assert a==len(sub) and a>=n
    assert clock(trial,precise=True)==(k-1+a,end,float(sub[-1]["dt_used"]),tail)
    proposal=lambda path:float(attributes(path,"/meta/dt_next")[0])
    limits=tomllib.loads((root/"config.toml").read_text())["solver"]
    check_proposals(sub,proposal(prior),proposal(trial),(rn,re),limits,free=True,capped_trial=True)
    # For a capped control the original rejected proposal is skipped.
    # Only the accepted physical state is expected to agree.
    if arm=="control" and n==1:
        subprocess.run(["h5diff","-q",original,trial,"/state","/state"],check=True)
    state=list(zip(initial["rho"],initial["T"],strict=True))
    radius=initial["r"][1:]
    heat,residual=[],[]
    for i,s in enumerate(sub,1):
        assert int(s["bins"])==n and int(s["step"])==k and s["mode"]=="trbdf2"
        changes=validate_pass(rows,s,radius,state)
        heat.append(changes[face-1][0])
        residual.append(thermal_residual(thermal,k,n,i,len(state),face,float(s["dt_used"])))
        file=folder/f"bins-{n}-step-{i}-end.h5"
        model,time,after=read(file,precise=True)
        assert model==cfg and time==stamp(s,"time") and after["r"]==initial["r"]
        assert state==list(zip(after["rho"],after["T"],strict=True))
        assert float(s["imbalance"])==float(s["dE_tot"])+float(s["flux_work"])-float(s["src_net"])
    escaped=sum(float(s["escaped_erg"]) for s in sub)
    signed=sum(float(s["imbalance"]) for s in sub)
    if summary is not None:
        subprocess.run(["h5diff","-q",file,trial],check=True)
        assert escaped==float(summary["escaped_erg"])>0 and signed==float(summary["imbalance_erg"])
    inner,outer=map(math.fsum,zip(*residual,strict=True))
    return dict(arm=arm,step=k,bins=n,shell=face,elapsed_s=math.fsum(float(s["dt_used"]) for s in sub),
                heat_erg=math.fsum(heat),
                residual_inner_erg=inner,residual_outer_erg=outer,
                T_K=state[face-1][1],outer_K=state[face][1],w_cm_s=after["w"][face],
                coldest=1+after["T"].index(min(after["T"])),min_K=min(after["T"]),
                escaped_erg=escaped,imbalance_erg=signed,
                absolute_over_escape=math.fsum(abs(float(s["imbalance"])) for s in sub)/escaped,
                stage_retries=rn,accuracy_retries=re,gmres=sum(int(s["gmres"]) for s in sub))


def verify_faces(stages,faces):
    for stage,face in zip(stages,faces,strict=True):
        for col in ("arm","step","bins","seq","stage","face"):
            assert str(stage[col])==face[col]
        for col,key in (("T1","inner_K"),("T2","outer_K"),("w","speed_cm_s"),("power","power_erg_s")):
            assert float(face[col])==stage[key],(col,face[col],stage[key])


def check_background(base):
    """Compare both fixed-state probes with the independent pressure survey."""
    peaks={int(x["step"]):int(x["peak_face"]) for x in records(ARCHIVE/"base-check.csv")
           if int(x["step"])>=464}
    for name,source,pairs in (
            ("fixed","pair",[(k,f) for k in (82,83) for f in (137,138,139)]),
            ("dense","core",list(peaks.items()))):
        zones={(int(x["step"]),int(x["zone"])):x for x in records(ARCHIVE/(source+".csv"))}
        expected=((k,f,a) for k,f in pairs for a in ARMS)
        for (k,f,arm),row in zip(expected,records(base/(name+".csv")),strict=True):
            assert (int(row["step"]),int(row["face"]),row["arm"])==(k,f,arm)
            a,b=zones[k,f],zones[k,f+1]
            p="gas" if arm in ("ambient","both") else "ambient"
            assert (row["left"],row["right"])==(a[p],b[p])
            assert (row["T1"],row["T2"])==(a["T_K"],b["T_K"])
            if arm in ("control","ambient"):
                assert (row["cp1"],row["cp2"])==(a["cp"],b["cp"])
            if arm=="control":
                r=float(a["r_cm"])
                assert float(row["power"])==4*math.pi*r*r*float(a["flux"])


def check_capacity(root,base):
    _,time,st=read(root/"ck/ck_000000082.h5",precise=True)
    periodic,_,history=check_history(base/"history")
    assert set(periodic)=={(s,k) for s in range(69,84) for k in range(137,141)}
    assert all(x["wt"]==0 for x in periodic.values())
    for k in range(69,84):
        step,hi,dt,lo=clock(root/"ck"/f"ck_{k:09d}.h5",precise=True)
        assert step==k
        now=Fraction(hi)+Fraction(lo)
        if k==69:
            initial=now
        else:
            assert now-previous==dt
        for j in range(137,141):
            assert periodic[k,j]["elapsed_s"]==float(now-initial)
        previous=now
    positive=[]
    for i,(x,T) in enumerate(zip(records(base/"capacity.csv"),st["T"],strict=True),1):
        assert int(x["step"])==82 and int(x["zone"])==i and float(x["T"])==T
        assert float(x["omega"])*time[0]==float(x["omega_t"])
        cp=float(x["direct"])
        assert cp*float(x["periodic"])>0 and float(x["full"])>0 and float(x["frozen"])>0
        assert cp-float(x["species"])>0
        if (82,i) in periodic:
            p=periodic[82,i]
            assert p["omega"]==float(x["omega"]) and p["periodic"]==float(x["periodic"])
            assert p["cp_check"]==cp
        if cp>0:
            positive.append(i)
    assert positive==[138,139]
    return history


def check(root,pin,base,out):
    results,stages=[],[]
    for arm in ARMS:
        meta=tomllib.loads((base/arm/"probe.toml").read_text())
        assert meta["arm"]==arm and meta["prefix_sha256"]==file_digest(pin)
        assert meta["zone_sha256"]==file_digest(root/"source/src/hydro/ZoneResponse.jl")
        attrs=meta["step"],meta["face"],meta["bins"]
        if arm=="control":
            k,face,bins=attrs
            assert attrs==(83,138,[1,2])
            pinned_provenance(root,pin,range(69,84))
        assert attrs==(k,face,bins)
        folder=base/arm/"trial"
        sub=iter(records(folder/"substeps.csv"))
        shells=list(records(folder/"shells.csv"))
        rows=iter(shells)
        thermal=iter(records(folder/"thermal.csv"))
        if arm=="both":
            assert not (folder/"bins-1.h5").exists() and not (folder/"resolution.csv").exists()
            levels=[(1,None)]
        else:
            levels=zip(bins,records(folder/"resolution.csv"),strict=True)
        for n,summary in levels:
            if summary is None:
                group=list(sub)
            else:
                assert int(summary["bins"])==n
                group=[next(sub) for _ in range(int(summary["accepted"]))]
            level=verify_level(root,folder,arm,k,face,n,summary,group,rows,thermal)
            selected=[s for s in shells if int(s["bins"])==n and int(s["shell"])==face]
            if summary is None:
                partial=transport(selected,level)
                costs=[{key:v for key,v in row.items() if key not in ("wall_s","allocated_bytes")} for row in group]
            else:
                results.append(transport(selected,level))
        for stream in (rows,sub,thermal):
            assert next(stream,None) is None
        stages.extend(dict(arm=arm,**s) for s in checked_stages(root,folder,face,k))
    verify_faces(stages,records(base/"faces.csv"))
    check_background(base)
    history=check_capacity(root,base)
    out.mkdir()
    save(out/"history.csv",history)
    save(out/"summary.csv",results)
    save(out/"partial.csv",[partial])
    save(out/"prefix.csv",costs)
    save(out/"stages.csv",stages)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise RuntimeError("Expected RUN PIN REPLAY_ROOT NEW_OUTPUT with assertions")
    check(*map(Path,sys.argv[1:]))
