"""Bound the growth change on fixed Run 60 states and check trace coverage."""
import math
from pathlib import Path
import sys

from check_growth_window import series_summary
from check_radiation_trace import rows,save
from check_step_growth import measure,growth_bounds
from cloud_prefix import pinned_provenance
from compare_cloud_states import read
from compare_projection_window import reference_window
from refinement_cost import stamp


def check(root,early,late,out):
    traced={r["step"]:r for r in growth_bounds(early)}
    for r in measure(early):
        bound=traced[r["step"]]
        assert bound["min_peak"]<=max(r["midpoint"],r["endpoint"])<=bound["max_peak"]
        # The observed ratio includes a multiply and a divide by dt.
        lo,hi=(r["observed"]+bound[k] for k in ("min_change","max_change"))
        tol=8*math.ulp(r["observed"])
        assert lo-tol<=r["proposed"]<=hi+tol
    limits=rows(late/"limits.csv")
    start,end=(int(limits[i]["step"]) for i in (0,-1))
    assert start==358 and end==664
    pinned_provenance(root,late/"prefix.sha256",range(start-1,end+1))
    bounds=list(growth_bounds(late))
    assert all(not row["temperature"] and not row["density"] for row in limits)
    assert all(row["max_peak"]<16 and row["max_change"]<=0 for row in bounds)
    cases=[]
    for group,subset in (
        ("shorter",[b for b in bounds if b["max_change"]<0]),
        ("undetermined",[b for b in bounds if b["min_change"]<0==b["max_change"]]),
        ("unchanged",[b for b in bounds if b["min_change"]==0])):
        cases.append(dict(group=group,count=len(subset),
            **{key:sum(int(b[key]) for b in subset)
               for key in ("next_newton_rejections","next_error_rejections")}))
    assert sum(c["count"] for c in cases)==len(bounds)
    log=rows(late/"solver.csv")
    totals=[]
    for a,b in ((357,516),(516,664)):
        totals.append(series_summary(f"{a}-{b}",float(log[a-1]["dt_s"]),reference_window(late,a,b)))
    # The later checkpoints remain diagnostic even when solve counts are low.
    samples=[]
    for k in range(516,end+1):
        _,t,x=read(root/"ck"/f"ck_{k:09d}.h5",precise=True)
        assert t==stamp(log[k-1],"time") and int(log[k-1]["step"])==k
        samples.append(dict(step=k,T=x["T"][0],rho=x["rho"][0],
                            Heplus=x["x_chem_3"][0],Hepp=x["x_chem_4"][0]))
    assert len({(s["Heplus"],s["Hepp"]) for s in samples})==1
    out.mkdir()
    for name,table in (("selection",cases),("bounds",bounds),("windows",totals),("centre",samples)):
        save(out/f"{name}.csv",table)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise RuntimeError("Expected RUN THROUGH357 THROUGH664 OUT with assertions")
    check(*map(Path,sys.argv[1:]))
