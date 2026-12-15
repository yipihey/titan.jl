"""Audit isolated and repeated growth limits, including discarded attempts."""
import math
from pathlib import Path
import subprocess
import sys

from check_radiation_trace import rows, save
from check_step_growth import growth_bounds,measure
from cloud_prefix import clock_after, pinned_provenance
from compare_cloud_states import compare, read
from compare_projection_window import reference_window, summary
from refinement_cost import attributes, counts, stamp


def check(root,prefix,trial,pairs,run):
    start = run["step"]
    stop = start+4
    pinned_provenance(root,prefix/"prefix.sha256",range(start,stop+1))
    original = reference_window(prefix,start,stop)
    previous = rows(prefix/"solver.csv")[start-1]
    assert int(previous["step"]) == start
    original_cap = float(previous["dt_s"])*run["observed"]
    cap = float(previous["dt_s"])*run["proposed"]
    control,first = [r for r in pairs if int(r["step"])==start+1]
    assert control["trial"]=="false" and first["trial"]=="true"
    assert float(first["proposed_s"]) == cap < float(control["proposed_s"])
    assert abs(original_cap-float(control["proposed_s"])) <= sys.float_info.epsilon*original_cap
    for a,b in (("dt_used","dt_s"),("niters","newton"),("gmres","gmres"),
                ("rejected_newton","rejected_newton"),("err_est","error_estimate")):
        assert control[a] == original[0][b]
    steps,path = trajectory(root,trial,start,previous,original)
    assert float(steps[0]["cap_s"])==cap
    assert float(steps[0]["proposal_s"])==float(control["proposed_s"])
    for a,b in (("dt_used","dt_s"),("niters","accepted_newton"),("gmres","gmres"),
                ("transfers","transfers"),("err_est","err_est"),("central_K","centre_K")):
        assert first[a]==steps[0][b]
    result = []
    for name,data in (("reference",original),("trial",steps)):
        item = summary(name,data)
        # The trial includes compilation and the reference was warm.
        del item["wall_s"]
        result.append(dict(start=start,stop=stop,**item))
    assert result[0]["duration_s"]==result[1]["duration_s"]
    return result, list(compare(root/"ck"/f"ck_{stop:09d}.h5",path))


def recorded_window(root,prefix,trial,start,out):
    """Test an unambiguous growth reduction with recorded stage counts."""
    r,=[row for row in growth_bounds(prefix) if row["step"]==start]
    assert r["min_peak"]==r["max_peak"]
    assert r["min_change"]==r["max_change"]<0
    run=dict(step=start,observed=r["outgoing"],proposed=r["outgoing"]+r["min_change"])
    pairs=rows(trial/"steps.csv")
    totals,fields=check(root,prefix,trial/str(start),pairs,run)
    out.mkdir()
    save(out/"work.csv",totals)
    save(out/"profiles.csv",fields)


def trajectory(root,trial,start,previous,original,warm=False,*,anchor=None,targets=None):
    path = root/"ck"/f"ck_{start:09d}.h5" if anchor is None else anchor
    config,t,state = read(path,precise=True)
    count = counts(path)
    proposal = float(attributes(path,"/meta/dt_next")[0])
    assert t == stamp(previous,"time") and stamp(original[-1],"time") > t
    steps = []
    tables = [rows(trial/(k+".csv")) for k in ("sequence","radiation","cost")]
    restart = rows(trial/"restart.csv") if (trial/"restart.csv").exists() else []
    if restart:
        assert warm and restart==[dict(step="150",exact="true")]
    if targets is not None:
        assert not warm and targets[-1]==stamp(original[-1],"time")
        goal = 1
    for k,(r,rad,cost) in enumerate(zip(*tables,strict=True),start+1):
        assert all(int(record["step"])==k for record in (r,rad,cost))
        if targets is None:
            second = warm and k>start+1 and not (restart and k>=150)
            goal = 1+int(second)
        assert r["dt_s"]==rad["dt_s"] and int(r["goal"])==goal
        assert float(r["proposal_s"]) == proposal
        path = trial/f"trial-{k}.h5"
        proposal = float(attributes(path,"/meta/dt_next")[0])
        assert float(r["next_s"]) == proposal
        cfg,epoch,fields = read(path,precise=True)
        assert cfg==config and fields["r"]==state["r"]
        assert min(fields["T"])>0 and min(fields["rho"])>0 and min(fields["E"])>=0
        assert epoch == clock_after(t,float(r["dt_s"])) == stamp(r,"time") and epoch>t
        if targets is not None:
            assert epoch <= targets[goal-1]
            goal += int(epoch==targets[goal-1])
        assert float(r["centre_xH2"])==fields["x_chem_2"][0]
        assert float(r["centre_K"])==fields["T"][0] and float(r["centre_rho"])==fields["rho"][0]
        new = counts(path)
        assert tuple(a-b for a,b in zip(new,count,strict=True)) == (
            1,int(r["rejected_newton"]),int(r["rejected_error"]))
        t,count = epoch,new
        steps.append(dict(r,absolute_erg=rad["absolute_erg"],wall_s=cost["wall_s"],mode="trbdf2"))
    assert t==stamp(original[-1],"time")
    assert targets is None or goal==len(targets)+1
    return steps,path


def series_summary(name, anchor_dt, steps):
    """Count all work, measure variation only until the target first limits a proposal."""
    total = summary(name,steps)
    intervals = [anchor_dt]
    for row in steps:
        if "cap_s" in row and float(row["cap_s"]) < float(row["proposal_s"]):
            # A retry can split this last interval. Both resulting durations
            # depend on the imposed clock, even if only the first was capped.
            break
        intervals.append(float(row["dt_s"]))
    ratios = [b/a for a,b in zip(intervals,intervals[1:]) if a != b]
    return dict(total,free_steps=len(intervals)-1,
                landing_rejections=sum(int(r["rejected_newton"])+int(r["rejected_error"])
                                       for r in steps[len(intervals)-1:]),
                accepted_newton=sum(int(r["accepted_newton"] if "accepted_newton" in r else r["newton"])
                                    for r in steps),
                largest_drop=1-min([1.0,*ratios]),
                reversals=sum((a<1)!=(b<1) for a,b in zip(ratios,ratios[1:])),
                log_variation=math.fsum(abs(math.log(x)) for x in ratios))


def series(root,prefix,hold,shrink,out):
    start,stop = 136,143
    pinned_provenance(root,prefix/"prefix.sha256",range(start-1,stop+1))
    original = reference_window(prefix,start,stop)
    previous = rows(prefix/"solver.csv")[start-2]
    assert int(previous["step"])==start-1
    anchor_dt = float(rows(prefix/"solver.csv")[start-1]["dt_s"])
    totals = [series_summary("reference",anchor_dt,original)]
    fields = []
    for name,trial in (("hold",hold),("shrink",shrink)):
        log,path = trajectory(root,trial,start-1,previous,original,warm=True)
        if (trial/"restart.csv").exists():
            assert name=="hold" and len(log)>15
        subprocess.run(["h5diff","-q",root/"ck"/f"ck_{start:09d}.h5",trial/f"trial-{start}.h5"],check=True)
        for i,(s,d) in enumerate(zip(log,rows(trial/"decisions.csv"),strict=True)):
            assert (s["step"],s["dt_s"],s["err_est"])==(d["step"],d["dt"],d["err"])
            assert (s["rejected_newton"],s["rejected_error"])==(d["rn"],d["re"])
            high = max(int(d["midpoint"]),int(d["endpoint"]))
            assert int(d["midpoint"])+int(d["endpoint"])<=int(s["accepted_newton"])
            active = i>0 and d["rn"]==d["re"]=="0" and 0<float(d["err"])<.15 and high>=16
            assert d["active"]==str(active).lower()
            if active:
                cauchy = d["cauchy"]=="true"
                factor = 1. if name=="hold" else (.9 if cauchy else max(.85,min(15/high,.95)))
                assert float(d["original"])== (1.2 if cauchy else 1.35)
                assert float(d["cap"])==factor
                assert float(s["next_s"])<=float(d["dt"])*factor
            else:
                assert d["original"]==d["cap"]
        totals.append(series_summary(name,anchor_dt,log[1:]))
        fields.extend(dict(arm=name,**f) for f in compare(root/"ck"/f"ck_{stop:09d}.h5",path))
    assert all(t["duration_s"]==totals[0]["duration_s"] and math.isfinite(t["absolute_erg"]) for t in totals)
    # Wall time is host dependent and may include compilation on restart.
    for t in totals:
        del t["wall_s"]
    out.mkdir()
    save(out/"work.csv",totals)
    save(out/"profiles.csv",fields)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1]=="--series":
        series(*map(Path,sys.argv[2:]))
        sys.exit(0)
    if sys.argv[1]=="--recorded":
        recorded_window(*map(Path,sys.argv[2:5]),int(sys.argv[5]),Path(sys.argv[6]))
        sys.exit(0)
    root,prefix,windows,paired,out = map(Path,sys.argv[1:])
    out.mkdir()
    totals = []
    for run in measure(prefix):
        k = run["step"]
        if k in (139,150):
            result,fields = check(root,prefix,windows/str(k),rows(paired),run)
            save(out/f"{k}.csv",fields)
            totals.extend(result)
    assert len(totals)==4
    save(out/"work.csv",totals)
