"""Separate Newton residuals, gas energy checks and stage work in a pinned replay."""
import csv
from math import fsum, ulp
from pathlib import Path
import sys
import tomllib

from check_hot_background import A_RAD
from check_radiation_trace import GAMMA, C2
from cloud_prefix import pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import save


def records(path):
    with path.open() as source:
        return list(csv.DictReader(source))


def startup(root):
    for name in ("cloud101","matched202"):
        run=root/name
        pinned_provenance(run,run/"pin/prefix.sha256",range(13))
        cfg=tomllib.loads((run/"config.toml").read_text())["radiation"]
        check(cfg["t_cmb"]==54.5 and cfg["edges_ev"][0]==0.7551,"Wrong background")
        bath=A_RAD*cfg["t_cmb"]**4
        for i in range(13):
            _,time,s=read(checkpoint(run,i),precise=True)
            excess=[fsum((e,-bath,lo))/bath for e,lo in zip(s["E_1"],s["ir_lo"],strict=True)]
            yield dict(shells=len(excess),step=i,time_s=fsum(time),minimum_K=min(s["T"]),
                       min_excess=min(excess),max_excess=max(excess),outer_excess=excess[-1])


def breakdown(root,data,*,retry=True):
    history=records(root/"pin/solver.csv")
    managed=history[0]
    step=int(managed["step"])
    pinned_provenance(root,root/"pin/prefix.sha256",range(step-1,step+len(history)))
    midpoint,endpoint=(s for s in records(root/"pin/h2_stages.csv") if int(s["step"])==step)
    check(all(int(row["step"])==step and row["stage"]==stage
              for row,stage in ((midpoint,"midpoint"),(endpoint,"endpoint"))),"Wrong H2 stages")
    seq,=records(data/"sequence.csv")
    for field in ("step","time_s","time_lo_s","dt_s","gmres","rejected_newton","rejected_error"):
        check(float(managed[field])==float(seq[field]),f"Replay changed {field}")
    check(int(seq["transfers"])+int(seq["reuses"])==
          int(managed["h2_transfers"])+int(managed["h2_reuses"]),"Wrong H2 evaluations")
    ends=records(data/"returns.csv")
    starts=records(data/"residuals.csv")
    gas=records(data/"closures.csv")
    if retry:
        # One reduction after exhausting the intermediate or endpoint
        # coupling loop. The latter may include a fresh endpoint solve.
        check(int(managed["rejected_newton"])==1 and int(managed["rejected_error"])==0
              and managed["mode"]=="trbdf2","Expected one Newton retry")
        cap=tomllib.loads((root/"config.toml").read_text())["solver"]["newton_max_iter"]
        rejected=len(ends)-int(midpoint["solves"])-int(endpoint["solves"])
        n=next((i for i,s in enumerate(ends[:rejected]) if float(s["theta"])==1),rejected)
        check(0<n<=cap and (n==rejected==cap or rejected-n in (cap,2*cap)),
              "Unexpected coupling budget")
        stages=[("full_TR",n)]
        if n<rejected:
            stages.append(("full_BDF",n+cap))
        if rejected-n==2*cap:
            stages.append(("fresh_BDF",rejected))
        stages.extend([("half_TR",rejected+int(midpoint["solves"])),("half_BDF",len(ends))])
    else:
        check(int(managed["rejected_newton"])==int(managed["rejected_error"])==0 and
              managed["mode"]=="trbdf2","Expected a single accepted TR-BDF2 attempt")
        n=int(midpoint["solves"])
        stages=(("TR",n),("BDF",n+int(endpoint["solves"])))
    calls=list(range(1,stages[-1][1]+1))
    check([int(s["call"]) for s in ends]==calls and
          all(s["converged"]=="true" for s in ends),"Unexpected Newton exit")
    check([int(s["call"]) for s in gas if s["phase"]=="held"]==calls,
          "Missing thermal check")
    # The reused preconditioner changes the first solve's path. Compare
    # measured diagnostics thereafter without inferring full state equality.
    if retry and rejected-n==2*cap:
        for table,first in ((ends,n+1),(starts,n+2)):
            def attempt(offset):
                return [{k:v for k,v in row.items() if k not in ("call","gmres")}
                        for row in table if first+offset<=int(row["call"])<=n+cap+offset]
            check(attempt(0)==attempt(cap),"Repeated endpoint traces differ")
    for s in starts:
        check(float(s["largest"])==abs(float(s["residual"]))/float(s["scale"])*float(s["weight"]),
              "Wrong weighted residual")
        check(all(0<=float(s[key])<=float(s["largest"]) for key in
                  ("ir","lw","outer_E_ir","outer_F_ir","outer_E_lw","outer_F_lw")),
              "Invalid band maximum")
    for s in gas:
        check(s["phase"] in ("held","trial") and int(s["call"]) in calls and
              s["dt"]==ends[int(s["call"])-1]["dt"],"Wrong thermal solve")
        terms=[float(s["temperature"])]
        if s["combined"]=="true":
            terms.extend(-float(s[f"E{g}"]) for g in range(1,7))
        # Allow one ulp per term at the scale of the absolute sum for
        # different summation orders in the independent gas check.
        check(abs(fsum(terms)-float(s["gas"]))<=len(terms)*ulp(fsum(map(abs,terms))),
              "Incorrect gas residual")
        signed=float(s["gas"])*float(s["dt"])
        limit=float(s["tol"])*float(s["energy"])
        check(abs(signed)/limit==float(s["ratio"]) and (abs(signed)<=limit)==(s["ok"]=="true"),
              "Inconsistent gas balance")
    # Check the actual crossover to the accepted attempt against native H2 records.
    check(int(ends[-1]["gmres"])==int(seq["gmres"]) and
          int(managed["newton"])==int(seq["accepted_newton"])==int(midpoint["newton"])+int(endpoint["newton"]),
          "Step work mismatch")
    prev=0
    accepted=dict(zip((s[0] for s in stages[-2:]),(midpoint,endpoint)))
    for name,last in stages:
        block=ends[prev:last]
        duration=float(seq["dt_s"])*(2 if retry and prev<rejected else 1)
        theta,factor=(.5,GAMMA) if name.endswith("TR") else (1.,C2)
        check(block and all(float(s["dt"])==duration*factor and
                            float(s["theta"])==theta for s in block),
              "Unexpected stage")
        work=int(block[-1]["gmres"])-(int(ends[prev-1]["gmres"]) if prev else 0)
        if name in accepted:
            native=accepted[name]
            check(work==int(native["gmres"]) and len(block)==int(native["solves"]) and
                  sum(int(s["niters"]) for s in block)==int(native["newton"]),"Stage work mismatch")
        residuals=[s for s in starts if prev<int(s["call"])<=last]
        held=[s for s in gas if prev<int(s["call"])<=last and s["phase"]=="held"]
        trials=[s for s in gas if prev<int(s["call"])<=last and s["phase"]=="trial"]
        # Only proposals that reached the gas check have a row. The
        # second proposal, if tried, excludes the IR correction.
        tested={}
        for trial in trials:
            tested.setdefault(trial["call"],trial)
        if retry and step==1197:
            check(len(tested)==len(held),"Missing trial in the original retry")
        first=list(tested.values())
        bad=[s for s in first if s["ok"]=="false"]
        def fraction(s,g):
            return abs(float(s[f"E{g}"])/float(s["gas"]))
        if step==1197 and name in ("full_BDF","fresh_BDF"):
            check(len(bad)==24 and all(s["k"]=="17" and s["combined"]=="true" for s in bad),
                  "Changed endpoint gas error location")
        peak=max(held,key=lambda s:float(s["ratio"]))
        yield dict(stage=name,calls=len(block),gmres=work,newton=sum(int(s["niters"]) for s in block),
                   held_fail=sum(s["ok"]=="false" for s in held),peak_shell=peak["k"],
                   peak_ratio=peak["ratio"],last_ratio=held[-1]["ratio"],trials=len(trials),
                   trial_fail=sum(s["ok"]=="false" for s in trials),
                   first_fail=len(bad),
                   fail_min=min((float(s["ratio"]) for s in bad),default=None),
                   fail_max=max((float(s["ratio"]) for s in bad),default=None),
                   fail_E2_min=min((fraction(s,2) for s in bad),default=None),
                   fail_E2_max=max((fraction(s,2) for s in bad),default=None),
                   fail_LW_max=max((fraction(s,3) for s in bad),default=None),
                   **{key:max(float(s[key]) for s in residuals) for key in
                      ("ir","lw","outer_E_ir","outer_F_ir","outer_E_lw","outer_F_lw")})
        prev=last


if __name__=="__main__":
    if len(sys.argv)==5 and sys.argv[1] in ("--accepted","--retry"):
        root,data,out=map(Path,sys.argv[2:])
        save(out,list(breakdown(root,data,retry=sys.argv[1]=="--retry")))
        raise SystemExit
    start,root,data,out=map(Path,sys.argv[1:])
    out.mkdir()
    save(out/"startup.csv",startup(start))
    save(out/"breakdown.csv",breakdown(root,data))
