"""Compare two IR interface discretizations on the Run 103 optical test interval."""
from decimal import localcontext
from math import fsum, pi
from pathlib import Path
import sys

from check_interface_factor import factor_builds
from check_hot_background import C
from check_ir_face_balance import STAGES, reconstruct
from cloud_ledger_balance import consistent
from check_matched_stages import stages
from check_native_surface_window import rows, solution
from check_optical_refinement import radiation
from check_precision_defect import checkpoint, fluxes, peaks, profiles, read, records, save
from cloud_prefix import curvature
from cloud_spectrum import check

FINISH = 1822
COUNTS = (1,2,4,8)
FACE = 30  # Face 1 is the origin. Face 30 bounds shell 29 on the outside.


def transported(work, radius, costs):
    """TR-BDF2 lab energy through the fixed sphere, including advection and work."""
    area = 4*pi*radius**2
    original = (r for r in rows(work/"face.csv") if r["face"]==FACE)
    matched = (r for r in rows(work/"rays/medium.csv") if r["k"]==FACE-1)
    for case in costs:
        name,count = case["method"],case["bins"]
        energy, flux, durations = [], [], []
        for seq,r in enumerate(rows(work/name/f"bins-{count}/steps.csv"),1):
            for j,(factor,weight) in enumerate(STAGES,1):
                seconds = r["dt_s"]*factor*weight
                if name=="window":
                    row = next(original)
                    check((row["name"],row["step"],row["j"],row["seconds"],row["r_cm"])==
                          (count,r["step"],j,seconds,radius),"Wrong control flux")
                    power = row["lab"]*area
                else:
                    row = next(matched)
                    check((row["parts"],row["seq"],row["theta"],row["r"])==
                          (count,seq,j/2,radius),"Wrong interface flux")
                    # The target is the power in the moment equation divided by c.
                    power = row["target"]*C
                energy.append(seconds*power)
                flux.append(seconds*row["comoving"])
                durations.append(seconds)
        consistent(fsum(flux)/fsum(durations),case["mean"],abs(case["mean"]),len(flux)+2)
        yield dict(method=name,bins=count,radius_cm=radius,lab_erg=fsum(energy),
                   comoving_erg=fsum(flux)*area)
    check(next(original,None) is None and next(matched,None) is None,"Extra flux measurements")


def audit(work, out):
    source = work/"input"
    origin = checkpoint(source,FINISH-1)
    cfg, start, initial = read(origin,precise=True)
    _, stop, _ = read(checkpoint(source,FINISH),precise=True)
    out.mkdir()
    paths = {str(n):n for n in COUNTS}
    control = reconstruct(work/"window",work/"face.csv",out/"control",paths,FINISH,
                          cfg,initial,start,stop,
                          lambda name,i:work/"window"/f"bins-{name}/tr-only-{i}.h5",
                          native_window=True,probe=FACE)
    joint, costs, comparisons, series = {}, [], [], []
    saved = list(records(work/"peaks.csv"))
    winners = {(r["name"],int(r["parts"]),int(r["step"])):r for r in saved}
    check(len(winners)==len(saved),"Duplicate controller replay")
    for name, count in paths.items():
        endpoints = {}
        for method in ("window","joint"):
            trial = work/method/f"bins-{name}"
            native = method=="window"
            summary, = solution(source,trial,FINISH-1,FINISH,count,control=native)
            check(summary["fixed_face"]==summary["edge"]==25 and summary["shock"]==26,
                  "Changed diagnostic surface or shock")
            steps = list(rows(trial/"steps.csv"))
            check(summary["accepted"]==count and summary["retries"]==0,
                  "This comparison requires one accepted advance per bin without retries")
            for r in steps:
                winner = winners.pop((method,count,int(r["step"])))
                check(float(winner["value"])==r["error_estimate"],"Controller replay changed")
                curvature(winner)
            if native:
                fields = control[name]
                reference = steps
                builds = []
            else:
                check([r["dt_s"] for r in steps]==[r["dt_s"] for r in reference],
                      "Different accepted schedules")
                fields = joint[name] = fluxes(initial,trial,steps,stage_files=True,
                                               endpoint_prefix="step")
                builds = factor_builds(trial,len(initial["T"]))
                check({(r["step"],r["theta"]) for r in builds}==
                      {(r["step"],theta) for r in steps for theta in (.5,1.)},
                      "Missing joint factor at an accepted stage")
            endpoints[method] = trial/f"step-{summary['step']}.h5"
            ledger = list(radiation(trial,26,origin,check_inner_hp=native))
            peak = max(ledger,key=lambda r:r["relative"])
            costs.append(dict(method=method,bins=count,accepted=summary["accepted"],
                              newton=sum(int(s["newton"]) for s in steps),
                              transfers=sum(int(s["transfers"]) for s in steps),
                              retries=summary["retries"],gmres=summary["gmres"],builds=len(builds),
                              h2_erg=summary["escaped_erg"],coupling=summary["max_coupling"],
                              accretion=summary["inflow_msun_yr"],imbalance=summary["abs_imbalance"],
                              radiation=fsum(r["absolute_erg"] for r in ledger),
                              peak_ratio=peak["relative"],shell=peak["shell"],group=peak["group"],
                              mean=fields[0][FACE-1],endpoint=fields[1][FACE-1]))
        for row in profiles(endpoints["window"],endpoints["joint"]):
            if row["field"] in ("rho","T","u","E_1","E_2","F_1","F_2","x_chem_1","x_chem_2","ir_history"):
                comparisons.append(dict(bins=count,**row))
        pair = {"window":control[name],"joint":joint[name]}
        series.extend(dict(bins=count,**row) for row in peaks(cfg,initial,pair,list(pair),interior=False))
    check(not winners,"Unexpected controller replay")
    save(out/"costs.csv",costs)
    save(out/"energy.csv",transported(work,initial["r"][FACE-1],costs))
    save(out/"fields.csv",comparisons)
    save(out/"between.csv",series)
    save(out/"joint.csv",peaks(cfg,initial,joint,list(paths),interior=False))
    with localcontext() as ctx:
        ctx.prec = 90
        save(out/"rays.csv",stages(source,work/"joint",work/"rays",FINISH,
                                    native_window=True,counts=COUNTS,zone=FACE-1))


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:]))
