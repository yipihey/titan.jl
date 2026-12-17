"""Compare first attempts, retries and exact endpoints on pinned Run 88 steps."""
import csv
from pathlib import Path
import sys
import tomllib

from check_native_retry_work import read, require, work
from cloud_prefix import file_digest, pinned_provenance
from lw_budget import paired_peaks


def compare(control, trial, step, case):
    original, = [r for r in read(control/"solver.csv") if int(r["step"])==step]
    runs = list(work(control,trial,newton_only=True,compare_retries=case!="control"))
    for name in ("conservation","h2_stages","radiation_budget","radiation_midpoints"):
        table = name+".csv"
        reference = [r for r in read(control/table) if int(r["step"])==step]
        require(reference and reference==read(trial/table),"Changed "+name)
    stages = read(trial/"h2_stages.csv")
    require([s["stage"] for s in stages]==["midpoint","endpoint"],"Missing stage")
    last = sum(int(s["solves"]) for s in stages)
    accepted = runs[-last:]
    require(all(r["converged"]=="true" for r in accepted)
            and sum(int(r["niters"]) for r in accepted)==int(original["newton"])
            and sum(r["linear_work"] for r in accepted)==sum(int(s["gmres"]) for s in stages),
            "Changed accepted work")
    failed = [r for r in runs if r["converged"]=="false"]
    require(len(failed)==int(original["rejected_newton"]),"Wrong failure count")
    stalls = read(trial/"stalls.csv") if (trial/"stalls.csv").exists() else []
    require([r["call"] for r in stalls]==[r["call"] for r in failed if r["line"]=="0"],
            "Unlogged early return")
    cfg = tomllib.loads((control/"config.toml").read_text())["solver"]
    updates = read(trial/"corrections.csv")
    starts = read(trial/"residuals.csv")
    for event in stalls:
        index = int(event["call"])-1
        call = runs[index]
        n = int(event["it"])
        gain = max(float(event["drop"]),float(event["last_drop"]))
        limit = float(event["tr_cap"])
        require(int(call["ncauchy"])>=2 and int(call["niters"])==n and
                float(event["dmax_acc"])<=cfg["newton_tol"] and
                limit==.5*cfg["newton_tol"] and call["trueres"]==event["tr_f"] and
                float(event["tr_f"])-limit>(cfg["newton_max_iter"]-n)*gain,
                "Unjustified early return")
        lo = int(runs[index-1]["gmres"]) if index else 0
        corrections = [r for r in updates if lo<int(r["gmres_total"])<=int(call["gmres"])]
        for iteration,key in ((n-1,"last_drop"),(n,"drop")):
            row = corrections[iteration-1]
            after = max(float(row["residual"]),float(row["other"]))
            history = [r for r in starts if r["call"]==call["call"] and int(r["it"])==iteration]
            require(history[-1]["reuse"]=="false" and float(row["dmax"])<=cfg["newton_tol"]
                    and after>limit and float(event[key])==max(float(history[-1]["largest"])-after,0.),
                    "Different fallback trajectory")
        if case=="all":
            require((event["res_conv"]=="true")==
                    (float(event["merit1_acc"])<=2*cfg["newton_tol"]),"Screen status differs")
    cost, = read(trial/"solver.csv")
    errors = read(trial/"errors.csv")
    peak = max(errors,key=lambda r:float(r["value"]))
    require(float(peak["value"])==float(cost["error_estimate"]),"Error peak mismatch")
    lw, = [r for r in errors if r["family"]=="E3"]
    path = f"ck/ck_{step:09d}.h5"
    band = paired_peaks(control/path,trial/path)
    require(band["group"]==3 and band["max_abs"]==0 and lw["dt"]==cost["dt_s"]
            and float(lw["after"])<=band["reference_peak"],"Unexpected LW endpoint")
    return dict(step=step,case=case,
                duration=cost["dt_s"],newton=cost["newton"],retries=len(failed),
                early=len(stalls),gmres=int(cost["gmres"]),original=int(original["gmres"]),
                accepted=sum(r["linear_work"] for r in accepted),
                fallback=sum(int(r["ncauchy"]) for r in runs),
                lw_work=sum(r["lw_work"] for r in runs),
                lw_only=sum(r["lw_only"] for r in runs),
                error=peak["value"],family=peak["family"],zone=peak["k"],
                component=peak["component"],lw_error=lw["value"],
                unshielded_end=band["reference_bound_s_inv"]*float(cost["dt_s"]),
                wall_s=cost["wall_s"])


def check_prefix(reference, trial):
    """A shorter rejected solve should change only subsequent cumulative counters."""
    def trajectories(directory):
        offset = 0
        rows = read(directory/"corrections.csv")
        for call in read(directory/"returns.csv"):
            end = int(call["gmres"])
            updates = [dict(row,gmres_total=int(row["gmres_total"])-offset)
                       for row in rows if offset<int(row["gmres_total"])<=end]
            yield call,updates
            offset = end

    for (before,old),(after,new) in zip(trajectories(reference),trajectories(trial),strict=True):
        shortened = after["line"]=="0" and len(new)<len(old)
        require(all(before[k]==after[k] for k in ("call","dt","theta","converged")) and
                (len(old)==len(new) or shortened) and new==old[:len(new)],
                "Changed Newton trajectory before retry")


def audit(root):
    control = root/"suite"
    pinned_provenance(control,root/"suite.sha256",[107,108,109,113,114])
    # Include the five reference tables as well as the checkpoint inputs.
    pinned = dict(line.split("  ",1)[::-1] for line in (root/"suite.sha256").read_text().splitlines())
    for table in ("solver","conservation","h2_stages","radiation_budget","radiation_midpoints"):
        name = table+".csv"
        require(file_digest(control/name)==pinned[name],"Reference changed in "+name)
    yield compare(control,root/"trace",108,"control")
    for folder,case in (("candidate","screened"),("unfiltered","all")):
        for step in (108,109,114):
            trial = root/folder/str(step)
            if step==108:
                require(read(trial/"errors.csv")==read(root/"trace/errors.csv"),"Different estimator")
                check_prefix(root/"trace",trial)
            elif case=="all":
                check_prefix(root/"candidate"/str(step),trial)
            yield compare(control,trial,step,case)


if __name__=="__main__":
    rows = list(audit(Path(sys.argv[1])))
    out = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
