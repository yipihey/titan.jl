"""Check an adaptive solver replay and its deferred fixed-population line test."""
from collections import defaultdict
from math import fsum
from pathlib import Path
import subprocess
import sys

from check_atomic_interval import rates
from check_growth_window import trajectory
from check_precision_newton import breakdown, records, verify_gas
from check_thermal_grid import profiles
from cloud_prefix import recorded_span
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import reference_window, save, summary
from refinement_cost import stamp


def rejected_checks(base,stages):
    """Resolve the failed midpoint checks by band, preserving the sign."""
    ends=records(base/"returns.csv")
    by_call=defaultdict(list)
    for row in records(base/"closures.csv"):
        by_call[int(row["call"])].append(row)
    n=0
    for stage in stages[:-2]:
        check(stage["stage"].endswith("_TR"),"Expected rejected midpoint only")
        for _ in range(stage["calls"]):
            n+=1
            held,first,second=by_call[n]
            check([r["phase"] for r in (held,first,second)]==["held","trial","trial"] and
                  all(r["ok"]=="false" for r in (held,first,second)) and
                  first["combined"]==second["combined"]=="true",
                  "Expected two failed combined-row corrections")
            for name,r in (("with_ir",first),("without_ir",second)):
                energy=float(r["energy"])
                gas=float(r["gas"])
                scale=float(r["dt"])/(float(r["tol"])*energy)
                others=fsum([float(r["temperature"])]+
                            [-float(r[f"E{g}"]) for g in (1,3,4,5,6)])
                yield dict(stage=stage["stage"],call=n,proposal=name,
                           trueres=ends[n-1]["trueres"],dmax=ends[n-1]["dmax"],
                           held_ratio=held["ratio"],k=r["k"],ratio=r["ratio"],
                           ir_fraction=-float(r["E1"])/gas,band2_fraction=-float(r["E2"])/gas,
                           lw_fraction=-float(r["E3"])/gas,other_than_band2=others*scale)


def response(path,steps,base):
    ends=records(path/"returns.csv")
    check([int(s["call"]) for s in ends]==list(range(1,len(ends)+1)) and
          all(s["converged"]=="true" for s in ends),"Missing or failed Newton call")
    check(int(ends[-1]["gmres"])==sum(int(s["gmres"]) for s in steps),"Different linear work")
    by_call=defaultdict(dict)
    for r in records(path/"closures.csv"):
        verify_gas(r)
        n=int(r["call"])
        check(1<=n<=len(ends) and r["dt"]==ends[n-1]["dt"],"Wrong gas check")
        check(r["phase"] not in by_call[n],"Repeated check on one solve")
        by_call[n][r["phase"]]=r
    check(set(by_call)==set(range(1,len(ends)+1)),"Missing gas checks")
    # This window starts before the trajectories diverge. The old first
    # correction and the frozen-slope calculation must agree at that point.
    initial=records(base/"closures.csv")
    check(initial[0]==by_call[1]["held"] and
          initial[1]==dict(by_call[1]["frozen"],phase="trial"),
          "First fixed-state comparison differs from the reference solve")
    changes=records(path/"response.csv")
    attempted=[n for n,rows in by_call.items() if rows["held"]["ok"]=="false"]
    check(len(attempted)==sum(int(s["thermal_trials"]) for s in steps) and
          len(changes)==2*len(attempted),"Expected one IR-inclusive proposal per failed check")
    check(all(s["thermal_trials"]==s["thermal_accepted"] for s in steps),
          "Expected every measured correction to pass the solver safeguards")
    for n,a,b in zip(attempted,changes[::2],changes[1::2],strict=True):
        check((a["phase"],b["phase"])==("frozen","line") and
              all(int(s["call"])==n and s["include_ir"]=="true" and
                  s["theta"]==ends[n-1]["theta"] for s in (a,b)),"Wrong correction pair")
        rows=by_call[n]
        held,trial,frozen,line=(rows[k] for k in ("held","trial","frozen","line"))
        room=float(held["tol"])-float(ends[n-1]["dmax"])
        check(all(float(s["room"])==room and 0<float(s["change"])<=room for s in (a,b)),
              "Correction exceeded Newton budget")
        check(dict(line,phase="trial")==trial,"Offline line response differs from actual proposal")
        second=rows.get("second")
        check((second is None)==(trial["ok"]=="true"),"Unexpected second correction")
        check((second or trial)["ok"]=="true","Accepted correction failed gas balance")
        yield dict(call=n,dt_s=held["dt"],theta=a["theta"],held=held["ratio"],
                   frozen=frozen["ratio"],frozen_zone=frozen["k"],line=line["ratio"],
                   line_zone=line["k"],second=second["ratio"] if second else None,
                   frozen_change=a["change"],line_change=b["change"],room=a["room"])


def report(root,out):
    anchor=root/"anchor"
    pin=anchor/"pin"
    first,last=recorded_span(pin,1)
    initial=records(pin/"diagnostics.csv")[0]
    ref=reference_window(pin,first,last,slice_clock=stamp(initial,"time"))
    original=summary("managed",ref)
    base=root/"baseline"
    stages=list(breakdown(anchor,base))
    replay=base/f"trial-{first+1}.h5"
    subprocess.run(["h5diff","-q",replay,checkpoint(anchor,first+1)],check=True)
    branch=root/"branch"
    steps,final=trajectory(anchor,branch,first,initial,ref)
    trial=summary("branch",steps)
    check(steps[0]["proposal_s"]==records(base/"sequence.csv")[0]["proposal_s"],
          "Different first proposals")
    out.mkdir()
    save(out/"stages.csv",stages)
    save(out/"rejected.csv",rejected_checks(base,stages))
    save(out/"work.csv",[original,trial])
    save(out/"response.csv",response(branch,steps,base))
    ends={"managed":checkpoint(anchor,last),"branch":final}
    save(out/"profiles.csv",profiles(*ends.values()))
    _,_,state=read(checkpoint(anchor,first),precise=True)
    save(out/"rates.csv",rates(anchor,state,ends,original["duration_s"]))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    report(*map(Path,sys.argv[1:]))
