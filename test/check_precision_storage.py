"""Measure the precision of gas storage and isotope drift on Run 99 clocks."""
from fractions import Fraction
from math import fsum, pi
from pathlib import Path
import sys
import tomllib

from check_compensated_exchange import radiation
from check_envelope_energy import in_both_references, isotope_changes
from check_hot_exchange_grid import check_calls
from check_growth_window import trajectory
from check_hot_ledger import density_change
from check_thermal_grid import profiles
from cloud_binding import CHI_H, M_H
from cloud_ledger_balance import rows
from cloud_prefix import clock_after, pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, shell_volume, verify_same_start
from compare_projection_window import records, reference_window, save, summary
from refinement_cost import stamp

START = 1059
TRIALS = ("factored", "shifted", "paired", "restored", "corrected")


def samples(root,folder,probes,steps,*,start=START,name=None,managed=False,precisions=(128,192),
            shifted=None,prefix="trial-"):
    cfg,clock,initial = read(checkpoint(root,start),precise=True)
    bc = tomllib.loads((root/"boundary.toml").read_text())
    params = tomllib.loads((root/"config.toml").read_text())
    offset = -CHI_H*params["microphysics"]["x_primordial"]/M_H
    inflow = -(4*pi*initial["r"][-1]**2)*bc["u_outer"]*bc["rho_outer"]
    check(inflow>0 and bc["outer_kind"]=="inflow" and bc["inner_kind"]=="wall","Unexpected inflow")
    if name is None:
        name=folder.name
    if shifted is None:
        shifted=name in TRIALS and name!="factored"
    tables = [rows(probes/f"{name}-{bits}.csv") for bits in precisions]
    pairs = iter(zip(*tables,strict=True))
    prev = initial
    for row in steps:
        step = int(row["step"])
        file = checkpoint(root,step) if managed else folder/f"{prefix}{step}.h5"
        c,t,s = read(file,precise=True)
        check(c==cfg and t==stamp(row,"time")==clock_after(clock,float(row["dt_s"])),"Changed time or config")
        cells = []
        for k in range(len(s["T"])):
            a,b = next(pairs)
            check((a["step"],a["k"])==(step,k+1) and all(a[j]==b[j] for j in
                  ("step","k","T","rho","mass","ychange","spacing")),"Unpaired precision samples")
            check((b["T"],b["rho"])==(s["T"][k],s["rho"][k]),"Mismatched gas profile")
            check(b["ychange"]==max(abs(s[f"Y_nuc_{j}"][k]-initial[f"Y_nuc_{j}"][k])
                                    for j in range(1,20)),"Wrong isotope inventory")
            volume = shell_volume(*s["r"][k:k+2])
            mass = float((Fraction(b["rho"])+Fraction(s["rho_lo"][k]))*Fraction(volume))
            check(mass==b["mass"] and mass>0,"Mass mismatch")
            b["precision"] = abs(b["change"]-a["change"])
            if "native_gap" in b:
                check(all(a[field]==b[field] for field in ("native_gap","shifted_gap")) and
                      b["change"]==b["shifted_gap" if shifted else "native_gap"],
                      "Unresolved gas gap or incorrect reference")
            b["iso_precision"] = abs(b["isotope"]-a["isotope"])
            b["dX"] = isotope_changes(initial,s,k)
            b["baryons"] = mass*b["dX"]
            cells.append(b)
        gap_g = float(density_change(prev,s)-Fraction(inflow)*Fraction(float(row["dt_s"])))
        reported = float(row["imbalance"])
        # Compare every arm in the original energy convention including
        # the boundary mass term. The remaining difference is in gas storage.
        raw,_ = in_both_references(reported,gap_g,offset,shifted)
        delta = fsum(b["change"] for b in cells)
        iso = fsum(b["isotope"] for b in cells)
        gaps=({key:fsum(b[key] for b in cells) for key in ("native_gap","shifted_gap")}
              if "native_gap" in cells[0] else {})
        yield dict(path=name,step=step,dt_s=row["dt_s"],reported=reported,mass_gap_g=gap_g,**gaps,
                   original=raw,correction=delta,wide=raw+delta,isotope=iso,
                   outer_isotope=fsum(b["isotope"] for b in cells[-10:]),
                   residual=fsum((raw,delta,-iso)),peak_dY=max(b["ychange"] for b in cells),
                   peak_dX=max(abs(b["dX"]) for b in cells),baryon_g=fsum(b["baryons"] for b in cells),
                   precision=fsum(b["precision"] for b in cells),
                   iso_precision=fsum(b["iso_precision"] for b in cells))
        clock,prev = t,s
    check(next(pairs,None) is None,"Extra precision samples")


def storage_stats(steps):
    row = {}
    for field in ("original","correction","wide","isotope","outer_isotope","residual"):
        v = [r[field] for r in steps]
        row[field] = fsum(v)
        row[field+"_abs"] = fsum(map(abs,v))
    for field in ("precision","iso_precision"):
        row[field] = fsum(r[field] for r in steps)
    for field in ("peak_dY","peak_dX"):
        row[field] = max(r[field] for r in steps)
    row["baryon_g"] = steps[-1]["baryon_g"]
    row["mass_gap_g"] = fsum(r["mass_gap_g"] for r in steps)
    return row


def totals(name,steps,work,rad):
    row = summary(name,work)
    row.update(storage_stats(steps))
    peak = max(rad,key=lambda r:float(r["relative"]))
    row.update(rad_peak=float(peak["relative"]),rad_shell=peak["shell"],rad_group=peak["group"],
               calls=0,taken=0,failed=0)
    return row


def report(data,experiment,out):
    root = data/"branch"
    pin = root/"pin"
    pinned_provenance(root,pin/"prefix.sha256",range(START,1065))
    first = next(iter(records(pin/"diagnostics.csv")))
    original = reference_window(pin,START,1064,slice_clock=stamp(first,"time"))
    summary_rows,all_steps,changes,budgets = [],[],[],[]
    solver = tomllib.loads((root/"config.toml").read_text())["solver"]
    for name in ("grid1","grid2","grid4",*TRIALS):
        trial = name in TRIALS
        folder = (experiment if trial else data)/name
        p = 4 if trial else int(name[-1])
        refs = original[:2] if trial else original
        t = stamp(first,"time")
        targets = []
        for ref in refs:
            for _ in range(p):
                t = clock_after(t,float(ref["dt_s"])/p)
                targets.append(t)
            check(t==stamp(ref,"time"),"Invalid target")
        work,_ = trajectory(root,folder,START,first,refs,targets=targets)
        probes = experiment/("trials" if trial else "probes")
        steps = list(samples(root,folder,probes,work))
        all_steps.extend(steps)
        rad = list(radiation(work,folder))
        budgets.extend(rad)
        stats = totals(name,steps,work,rad)
        if name=="corrected":
            check_calls(folder,solver,work,stats)
        summary_rows.append(stats)
        if name=="grid4":
            control = work[:8]
            summary_rows.append(totals("control",steps[:8],control,rad[:8]))
        if trial:
            verify_same_start(checkpoint(root,START),folder/"initial.h5")
            check(len(work)==8,"Unexpected extra substeps")
            for r,ref in zip(work,control,strict=True):
                check(stamp(r,"time")==stamp(ref,"time") and r["dt_s"]==ref["dt_s"],"Unmatched step")
                k = int(r["step"])
                a,b = (d/f"trial-{k}.h5" for d in (data/"grid4",folder))
                if name=="restored":
                    verify_same_start(experiment/"paired"/b.name,b)
                for delta in profiles(a,b):
                    changes.append(dict(path=name,step=k,error_delta=float(r["err_est"])-float(ref["err_est"]),**delta))
    out.mkdir()
    save(out/"steps.csv",all_steps)
    save(out/"summary.csv",summary_rows)
    save(out/"radiation.csv",budgets)
    save(out/"profiles.csv",changes)


if __name__=="__main__":
    report(*map(Path,sys.argv[1:]))
