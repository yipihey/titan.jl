"""Separate Newton residuals, thermal tests and accepted stage work at step 1197."""
import csv
from math import fsum
from pathlib import Path
import sys
import tomllib

from check_hot_background import A_RAD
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


def breakdown(root,data):
    pinned_provenance(root,root/"pin/prefix.sha256",[1196,1197])
    managed,=records(root/"pin/solver.csv")
    midpoint,endpoint=records(root/"pin/h2_stages.csv")
    seq,=records(data/"sequence.csv")
    for field in ("step","time_s","time_lo_s","dt_s","gmres","rejected_newton","rejected_error"):
        check(float(managed[field])==float(seq[field]),f"Replay changed {field}")
    check(int(seq["transfers"])+int(seq["reuses"])==
          int(managed["h2_transfers"])+int(managed["h2_reuses"]),"Wrong H2 evaluations")
    ends=records(data/"returns.csv")
    starts=records(data/"residuals.csv")
    gas=records(data/"closures.csv")
    check([int(s["call"]) for s in ends]==list(range(1,60)) and
          all(s["converged"]=="true" for s in ends),"Unexpected Newton exit")
    check([int(s["call"]) for s in gas if s["phase"]=="held"]==list(range(1,60)),
          "Missing thermal check")
    # The reused preconditioner changes the first solve's path. Compare
    # measured diagnostics thereafter without inferring full state equality.
    for table,first in ((ends,4),(starts,5)):
        def attempt(offset):
            return [{k:v for k,v in row.items() if k not in ("call","gmres")}
                    for row in table if first+offset<=int(row["call"])<29+offset]
        check(attempt(0)==attempt(25),"Repeated endpoint traces differ")
    for s in starts:
        check(float(s["largest"])==abs(float(s["residual"]))/float(s["scale"])*float(s["weight"]),
              "Wrong weighted residual")
        check(all(0<=float(s[key])<=float(s["largest"]) for key in
                  ("ir","lw","outer_E_ir","outer_F_ir","outer_E_lw","outer_F_lw")),
              "Invalid band maximum")
    for s in gas:
        signed=float(s["gas"])*float(s["dt"])
        limit=float(s["tol"])*float(s["energy"])
        check(abs(signed)/limit==float(s["ratio"]) and (abs(signed)<=limit)==(s["ok"]=="true"),
              "Inconsistent gas balance")
    # Check the actual crossover to the accepted attempt against native H2 records.
    check(int(ends[-1]["gmres"])==int(seq["gmres"]) and
          int(ends[56]["gmres"])-int(ends[52]["gmres"])==int(midpoint["gmres"]) and
          int(ends[58]["gmres"])-int(ends[56]["gmres"])==int(endpoint["gmres"]),
          "Stage work mismatch")
    prev=0
    for name,last in (("full_TR",3),("full_BDF",28),("fresh_BDF",53),("half_TR",57),("half_BDF",59)):
        block=ends[prev:last]
        check(len({s["dt"] for s in block})==1 and
              all(float(s["theta"])==(.5 if name.endswith("TR") else 1.) for s in block),
              "Unexpected stage")
        work=int(block[-1]["gmres"])-(int(ends[prev-1]["gmres"]) if prev else 0)
        residuals=[s for s in starts if prev<int(s["call"])<=last]
        held=[s for s in gas if prev<int(s["call"])<=last and s["phase"]=="held"]
        trials=[s for s in gas if prev<int(s["call"])<=last and s["phase"]=="trial"]
        # The first thermal trial includes IR. A possible second excludes it.
        first=[next(s for s in trials if s["call"]==r["call"]) for r in held]
        bad=[s for s in first if s["ok"]=="false"]
        def fraction(s,g):
            return abs(float(s[f"E{g}"])/float(s["gas"]))
        if name in ("full_BDF","fresh_BDF"):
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
    start,root,data,out=map(Path,sys.argv[1:])
    out.mkdir()
    save(out/"startup.csv",startup(start))
    save(out/"breakdown.csv",breakdown(root,data))
