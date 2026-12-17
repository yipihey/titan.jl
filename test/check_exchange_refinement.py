"""Audit matched clocks around Run 93's first backward Euler fallback."""
import csv
import argparse
from pathlib import Path
import subprocess
import tomllib

from check_exchange_fallback import report, require, path
from check_native_surface_window import M_SUN, verify_window, rows,read as records
from cloud_prefix import file_digest, clock
from compare_cloud_states import compare, read


def identical(a,b):
    subprocess.run(["h5diff","-q",a,b],check=True)


def measurements(original,candidate,folder,counts=(1,2,4,8),method="aligned"):
    # The instrumented step defines the comparison clock. Verify its
    # input, stage and work records against the original pinned branch.
    old,new = list(report(original,candidate))
    if (folder/"input").is_dir():
        for name in ("config.toml","boundary.toml","ck/ck_000000244.h5","ck/ck_000000245.h5"):
            require(file_digest(folder/"input"/name)==file_digest(candidate/name),
                    "Changed refinement input "+name)
    # The direct and managed runs omit the diagnostic instrumentation.
    # Use their exact state as reference, checking the trace separately.
    root = folder/"managed"
    for name in ("config.toml","boundary.toml","radiation_budget.csv","h2_stages.csv",
                 "radiation_midpoints.csv","conservation.csv"):
        require(file_digest(root/name)==file_digest(candidate/name),"Changed file "+name)
    identical(path(root,244),path(candidate,244))
    event, = records(root/"solver.csv")
    traced, = records(candidate/"solver.csv")
    for r in (event,traced):
        del r["wall_s"]
    require(event==traced,"Trace changed solver decisions")
    event={k:float(v) for k,v in event.items() if k not in ("mode","next_limiter")}
    _,end,fields = read(path(root,245),precise=True)
    require(end==(event["time_s"],event["time_lo_s"]) and
            float(new["duration_s"])==4*float(old["duration_s"]),"Changed reference clock")
    surface = tomllib.loads((root/"status.toml").read_text())["M_surface"]
    face, = [i for i,m in enumerate(fields["m"]) if m/M_SUN==surface and i>0]
    results,states = [],{}
    early = clock(path(original/"replay",245),precise=True)[1::2]
    intervals = [("trace_direct",path(candidate,245),path(root,245))]
    for n in counts:
        trial = folder/method/f"bins-{n}"
        result, = verify_window(root,trial,244,245,n,{245:event},{245:face},control=False)
        samples = list(rows(trial/"steps.csv"))
        # The controller may subdivide each requested interval again.
        # Report the actual grid. Nominal bin ratios are not convergence orders.
        require(result["accepted"]>=n and all(0<r["dt_s"]<=event["dt_s"]/n
            for r in samples),"Step larger than target spacing")
        results.append(dict(**result,min_dt_s=min(r["dt_s"] for r in samples),
                            newton=sum(int(r["newton"]) for r in samples),
                            transfers=sum(int(r["transfers"]) for r in samples),
                            peak_error=max(r["error_estimate"] for r in samples)))
        states[n] = trial/f"step-{result['step']}.h5"
        if n==1:
            identical(path(root,245),states[n])
            require(len(samples)==1 and samples[0]["retries"]==0 and all(
                samples[0][k]==event[k] for k in ("newton","gmres","error_estimate")),
                "Changed direct step")
        for r in samples:
            if (r["time_s"],r["time_lo_s"])==early:
                intervals.append((f"fallback_n{n}",path(original/"replay",245),
                                  trial/f"step-{int(r['step'])}.h5"))
    intervals.extend((f"n{n}_n{m}",states[n],states[m]) for n,m in zip(counts,counts[1:]))
    if (folder/"direct245").is_dir():
        # Locate the exact clock, since the unmodified solver can retry.
        full = path(folder/"direct245",245)
        identical(path(folder/"direct245",244),path(root,244))
        if method=="direct" and 2 in counts:
            identical(full,folder/"direct/bins-2/step-245.h5")
        cap_clock = clock(full,precise=True)[1::2]
        for n in counts:
            trial = folder/method/f"bins-{n}"
            for r in rows(trial/"steps.csv"):
                if (r["time_s"],r["time_lo_s"])==cap_clock:
                    intervals.append((f"half_n{n}",trial/f"step-{int(r['step'])}.h5",full))
    diffs = [dict(pair=label,**r) for label,a,b in intervals for r in compare(a,b)]
    return results,diffs


def paired(folder,counts):
    """Compare both selections at every common requested clock, including both clock words."""
    for n in counts:
        selected=[]
        for method in ("aligned","direct"):
            trial=folder/method/f"bins-{n}"
            ends={}
            for r in rows(trial/"steps.csv"):
                ends[int(r["bin"])]=trial/f"step-{int(r['step'])}.h5"
            require(set(ends)==set(range(1,n+1)),"Missing target clock")
            selected.append(ends)
        for i in range(1,n+1):
            a,b=(ends[i] for ends in selected)
            for item in compare(a,b):
                yield dict(bins=n,target=i,**item)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sources",nargs=3,type=Path,metavar="INPUT")
    parser.add_argument("out",type=Path)
    parser.add_argument("--method",choices=("aligned","direct","both"),default="aligned")
    parser.add_argument("--counts",nargs="+",type=int,default=[1,2,4,8])
    args=parser.parse_args()
    require(args.counts==sorted(set(args.counts)) and args.counts[0]==1,"Invalid bins")
    both=args.method=="both"
    outputs={}
    for method in (("aligned","direct") if both else (args.method,)):
        steps,profiles=measurements(*args.sources,counts=args.counts,method=method)
        prefix=method+"-" if both else ""
        outputs[prefix+"steps"]=steps
        outputs[prefix+"profiles"]=profiles
    if both:
        outputs["paired"]=list(paired(args.sources[2],args.counts))
    args.out.mkdir()
    for name,items in outputs.items():
        with (args.out/(name+".csv")).open("x") as stream:
            writer=csv.DictWriter(stream,items[0],lineterminator="\n")
            writer.writeheader()
            writer.writerows(items)
