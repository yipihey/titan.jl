"""Measure, without assuming equivalence, a single weak-band solve."""
import csv
import sys
import subprocess
import tomllib
from pathlib import Path

from check_stalled_retry import compare as check_control, read, require
from cloud_ray_balance import history
from compare_cloud_states import compare, differences, read as state
from lw_budget import paired_peaks


def donor_flux(path):
    """Compare with the thin flux scale from ResidualAssembly._thin_flux_over_c."""
    _,_,fields = state(path)
    energy,flux = fields["E_3"],fields["F_3"]
    require(min(energy)>0 and len(flux)==len(energy)+1 and flux[0]==0 and flux[-1]>=0,
            "Invalid energies or missing external donor")
    return [0.]+[f/(2.99792458e10*energy[j-1 if f>=0 else j]) for j,f in enumerate(flux[1:],1)]


def verify(suite, pair, mode):
    control, weak = pair/"control", pair/mode
    old, = read(control/"solver.csv")
    new, = read(weak/"solver.csv")
    n = int(old["step"])
    check_control(suite,control,n,"control")
    require(all(new[k]==old[k] for k in ("step","time_s","time_lo_s","dt_s","mode")),
            "Compare only identical physical intervals")
    seed = f"ck/ck_{n-1:09d}.h5"
    subprocess.run(["h5diff","-q",control/seed,weak/seed],check=True)
    cfg = tomllib.loads((suite/"config.toml").read_text())["solver"]
    tol = cfg["newton_tol"]
    calls = read(weak/"returns.csv")
    events = read(weak/"checks.csv") if (weak/"checks.csv").exists() else []
    changed = [row for row in events if row["ok"]=="true"]
    require(int(calls[-1]["gmres"])==int(new["gmres"]),"Missing solver work")
    if not changed:
        check_control(suite,weak,n,"control")
    if mode=="physical":
        changes = read(weak/"changes.csv")
        require(len(changes)==len(read(weak/"corrections.csv")),"Incomplete raw update history")
        for row in changes:
            a,b = float(row["before"]),float(row["after"])
            require(a>0 and abs(b-a)/a==float(row["change"]),"Invalid raw LW change")
        for event in changed:
            update, = [r for r in changes if (r["call"],r["it"])==(event["call"],event["it"])]
            require(float(update["change"])<=cfg["dterr_rtol"],"Raw LW change too large")
    for row in changed:
        call = calls[int(row["call"])-1]
        require(call["converged"]=="true" and call["niters"]==row["it"] and
                call["dmax"]==row["lw"] and float(row["nonlw"])<=tol<float(row["lw"])
                <=cfg["dterr_rtol"] and float(row["ratio"])<=cfg["h2_coupling_tol"] and
                max(map(float,(row["direct"],row["residual"],row["other"],call["trueres"])))<=tol,
                "Weak update exceeded a guard")
    for folder,cost in ((control,old),(weak,new)):
        stages = read(folder/"h2_stages.csv")
        require([r["stage"] for r in stages]==["midpoint","endpoint"] and
                all(max(float(r["thermal"]),float(r["relative"]))<=cfg["h2_coupling_tol"]
                    for r in stages),"Line transfer failed")
        conservation, = read(folder/"conservation.csv")
        imbalance = abs(float(conservation["imbalance"])/float(conservation["flux_work"]))
        print(folder.name,cost["newton"],cost["gmres"],cost["error_estimate"],imbalance,file=sys.stderr)
    end = f"ck/ck_{n:09d}.h5"
    print(paired_peaks(control/end,weak/end),file=sys.stderr)
    return compare_fields(control,weak,n,old)


def compare_fields(control,weak,n,old):
    end = f"ck/ck_{n:09d}.h5"
    fields = list(compare(control/end,weak/end))
    fields.append(differences(float(old["time_s"]),"F_3_over_cE_donor",
                              donor_flux(control/end),donor_flux(weak/end)))
    nz, = [row["entries"] for row in fields if row["field"]=="T"]
    original,trial = [history(folder/end,nz) for folder in (control,weak)]
    for k,name in enumerate(("ir_in","ir_out")):
        a,b = [[float(v) for v in data[k]] for data in (original,trial)]
        low = [[float(v) for v in data[k+2]] for data in (original,trial)]
        fields.append(differences(float(old["time_s"]),name,a,b,low))
    return fields


if __name__=="__main__":
    rows = verify(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3])
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
