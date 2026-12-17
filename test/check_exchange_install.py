"""Audit an integrated solver replay against the archived separate gas-row trial."""
import argparse
import csv
import math
from pathlib import Path
import tomllib

from check_exchange_refinement import compare, file_digest, identical, records, require, rows, verify_window
from check_hot_retries import integrated_groups


def spectrum(trial, budget):
    powers=iter(rows(trial/"powers.csv"))
    def cells(step):
        for k in range(1,102):
            samples=[]
            for g in range(1,7):
                r=next(powers,None)
                require(r and (r["step"],r["shell"],r["group"])==(step,k,g),"Missing stage power")
                samples.append((r["tr_erg_s"],r["bdf_erg_s"]))
            yield k,samples,None,None
    totals=[integrated_groups(cells(r["step"]),r["dt_s"],r) for r in budget]
    require(next(powers,None) is None,"Unexpected trailing stage powers")
    return {f"g{i+1}_{name}_erg":math.fsum(t[j][i] for t in totals)
            for i in range(6) for j,name in ((2,"absolute"),(3,"signed"))}


def audit(archive, replay, counts, differences=None, *, powers=False, baseline="direct"):
    root=archive/"managed"
    rad=tomllib.loads((root/"config.toml").read_text())["radiation"]
    require(rad["ngroups"]==6 and rad["edges_ev"][1:3]==[11.2,13.58993546844375],
            "Expected LW in group 3")
    event,=records(root/"solver.csv")
    reference={k:float(v) for k,v in event.items() if k not in ("mode","next_limiter")}
    face=int(list(rows(root/"diagnostics.csv"))[-1]["j_surface"])-1
    for n in counts:
        original = archive/baseline/f"bins-{n}"
        trial = replay/f"bins-{n}"
        summary,=verify_window(root,trial,244,245,n,{245:reference},{245:face},control=False)
        if differences is None:
            for name in ("conservation", "diagnostics", "faces", "groups", "lines", "surface"):
                require(file_digest(original/(name+".csv")) == file_digest(trial/(name+".csv")),
                        f"Changed {name} at {n} subdivisions")
        events = records(trial/"steps.csv")
        for a,b in zip(events,records(original/"steps.csv"),strict=True):
            for key in ("wall_s","allocated","peak_rss"):
                del a[key], b[key]
            require(all(a[k]==b[k] for k in ("step","ref","bin","time_s","time_lo_s","dt_s","retries")),
                    "Different accepted grid or retries")
            name=f"step-{a['step']}.h5"
            if differences is None:
                require(a==b, f"Different solver decisions at {n} subdivisions")
                identical(original/name,trial/name)
            else:
                for item in compare(original/name,trial/name):
                    differences.append(dict(bins=n,step=a["step"],**item))
        budget = list(rows(trial/"radiation_budget.csv"))
        if baseline=="direct" and n in (1,2):
            source = "managed" if n==1 else "direct245"
            prior, = rows(archive/source/"radiation_budget.csv")
            require(budget[0]==prior, f"Changed first radiation budget at {n} subdivisions")
        for r,e in zip(budget,events,strict=True):
            require(r["step"]==int(e["step"]) and r["dt_s"]==float(e["dt_s"]),
                    "Radiation budget timing mismatch")
            require(all(map(math.isfinite,r.values())) and 1<=r["group"]<=6 and 1<=r["shell"]<=101
                    and r["absolute_erg"]>=abs(r["signed_erg"])
                    and r["absolute_erg"]>=r["gross_erg"]>=0 and r["energy_erg"]>0
                    and r["relative"]==r["gross_erg"]/r["energy_erg"],"Invalid radiation totals")
        peak = max(budget,key=lambda r:r["relative"])
        escaped = math.fsum(r["h2_escaped_erg"] for r in rows(trial/"conservation.csv"))
        absolute = math.fsum(r["absolute_erg"] for r in budget)
        yield dict(bins=n,accepted=len(events),gmres=summary["gmres"],retries=summary["retries"],
                   abs_imbalance=summary["abs_imbalance"],absolute_erg=absolute,
                   signed_erg=math.fsum(r["signed_erg"] for r in budget),
                   escaped_erg=escaped,absolute_over_escaped=absolute/escaped,
                   **{k:peak[k] for k in ("step","shell","group","relative")},
                   **(spectrum(trial,budget) if powers else {}))


def save(path,data):
    with path.open("x") as stream:
        writer=csv.DictWriter(stream,data[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("replay",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("counts",type=int,nargs="+")
    parser.add_argument("--powers",action="store_true",help="require and integrate all shell and group residuals")
    parser.add_argument("--compare",action="store_true",
                        help="measure state differences on an identical time grid instead of requiring exact equality")
    args=parser.parse_args()
    diffs=[] if args.compare else None
    data=list(audit(args.archive,args.replay,args.counts,diffs,powers=args.powers))
    args.output.mkdir()
    save(args.output/"budgets.csv",data)
    if diffs is not None:
        save(args.output/"differences.csv",diffs)
