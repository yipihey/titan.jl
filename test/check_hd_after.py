"""Identify the time estimator maximum in every attempt of diagnostic step 500."""
import math
from pathlib import Path
import sys

from cloud_boundary_work import records
from cloud_prefix import clock, clock_after
from compare_projection_window import save
from refinement_cost import counts, stamp


def check(trial, trace):
    if not __debug__:
        raise ValueError("Assertions required")
    log = list(records(trial/"sequence.csv"))
    event, = [r for r in log if r["step"]=="500"]
    old,new = [trial/f"trial-{n}.h5" for n in (499,500)]
    before,after = [clock(p,precise=True) for p in (old,new)]
    assert (before[0],after[0])==(499,500)
    assert clock_after((before[1],before[3]),after[2])==(after[1],after[3])==stamp(event,"time")
    assert tuple(y-x for x,y in zip(counts(old),counts(new),strict=True))==(1,0,3)
    assert (event["rejected_newton"],event["rejected_error"],event["gmres"])==("0","3","39")
    assert float(event["cap_s"])>float(event["proposal_s"])>after[2]==float(event["dt_s"])
    groups = {}
    for r in records(trace):
        assert r["step"]=="500"
        family = r["family"]
        terms = groups.setdefault(float(r["dt"]),{})
        assert family not in terms
        terms[family] = {k:float(v) for k,v in r.items() if k!="family"}
    assert len(groups)==4 and list(groups)==sorted(groups,reverse=True)
    assert list(groups)[0]==float(event["proposal_s"]) and list(groups)[-1]==after[2]
    for dt,terms in groups.items():
        assert set(terms)==set("E E1 E2 E3 E4 E5 E6 T rho u w x y".split())
        ir = terms["E1"]
        others = max(v["value"] for k,v in terms.items() if k not in ("E1","E"))
        assert ir==terms["E"] and ir["emax"]==ir["value"]>others and ir["component"]==1
        assert all(v["emax"]==ir["emax"] and v["limit"]==ir["limit"] for v in terms.values())
        assert (ir["emax"]<=ir["limit"])==(dt==after[2])
        if dt==after[2]:
            assert ir["emax"]==float(event["err_est"])
        yield dict(dt_s=dt,ir_shell=int(ir["k"]),ir_error=ir["value"],limit=ir["limit"],
                   lw_error=terms["E3"]["value"],largest_other=others)


if __name__=="__main__":
    trial,trace,out=map(Path,sys.argv[1:])
    save(out,check(trial,trace))
