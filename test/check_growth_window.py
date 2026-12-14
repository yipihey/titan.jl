"""Audit the two one-proposal trials, including work lost on rejected attempts."""
from pathlib import Path
import sys

from check_radiation_trace import rows, save
from check_step_growth import measure
from cloud_prefix import clock_after, pinned_provenance
from compare_cloud_states import compare, read
from compare_projection_window import reference_window, summary
from refinement_cost import counts, stamp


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
    path = root/"ck"/f"ck_{start:09d}.h5"
    config,t,state = read(path,precise=True)
    count = counts(path)
    assert t == stamp(previous,"time") and stamp(original[-1],"time") > t
    steps = []
    tables = [rows(trial/(k+".csv")) for k in ("sequence","radiation","cost")]
    for k,(r,rad,cost) in enumerate(zip(*tables,strict=True),start+1):
        assert all(int(record["step"])==k for record in (r,rad,cost))
        assert r["dt_s"]==rad["dt_s"] and r["goal"]=="1"
        assert float(r["proposal_s"]) == float(control["proposed_s"] if not steps else steps[-1]["next_s"])
        path = trial/f"trial-{k}.h5"
        cfg,epoch,fields = read(path,precise=True)
        assert cfg==config and fields["r"]==state["r"]
        assert min(fields["T"])>0 and min(fields["rho"])>0 and min(fields["E"])>=0
        assert epoch == clock_after(t,float(r["dt_s"])) == stamp(r,"time") and epoch>t
        assert float(r["centre_xH2"])==fields["x_chem_2"][0]
        assert float(r["centre_K"])==fields["T"][0] and float(r["centre_rho"])==fields["rho"][0]
        new = counts(path)
        assert tuple(a-b for a,b in zip(new,count,strict=True)) == (
            1,int(r["rejected_newton"]),int(r["rejected_error"]))
        t,count = epoch,new
        steps.append(dict(r,absolute_erg=rad["absolute_erg"],wall_s=cost["wall_s"],mode="trbdf2"))
    assert t==stamp(original[-1],"time") and float(steps[0]["cap_s"])==cap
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


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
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
