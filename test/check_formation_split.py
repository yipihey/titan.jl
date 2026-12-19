"""Matched physical-time audit of the formation energy split, including mass inflow."""
from math import fsum, isfinite
from pathlib import Path
import sys
import tomllib

from check_formation_transport import closure
from check_precision_storage import samples
from cloud_binding import CHI_H, M_H
from cloud_common_time import time
from cloud_ledger_balance import rows
from cloud_spectrum import check, checkpoint
from compare_cloud_states import differences, read
from compare_projection_window import records, save
from refinement_cost import counts, stamp


def collect(root,work,probes,out,names,*,start=623,finish=627):
    cfg = tomllib.loads((root/"config.toml").read_text())
    offset = -CHI_H*cfg["microphysics"]["x_primordial"]/M_H
    _,_,initial = read(checkpoint(root,start),precise=True)
    _,stop,baseline = read(checkpoint(root,finish),precise=True)
    result,profiles = [],[]
    for name in names:
        folder = work/name
        sequence = list(records(folder/"sequence.csv"))
        check(stamp(sequence[-1],"time")==stop,"Different final clocks")
        storage = samples(root,folder,probes,sequence,start=start,shifted=name!="control")
        native = rows(probes/f"{name}-native.csv")
        stages = iter(rows(probes/f"{name}-stages.csv"))
        previous = counts(checkpoint(root,start))
        for i,(s,r,p,n) in enumerate(zip(sequence,rows(folder/"radiation.csv"),storage,native,strict=True),start+1):
            check(i==r["step"]==p["step"]==n["step"] and float(s["dt_s"])==r["dt_s"],"Misaligned budget")
            file = folder/f"trial-{i}.h5"
            current = counts(file)
            changes = tuple(a-b for a,b in zip(current,previous))
            check(changes==(1,int(s["rejected_newton"]),int(s["rejected_error"])),"Controller mismatch")
            previous = current
            a,b = next(stages),next(stages)
            check(a["step"]==b["step"]==i and (a["j"],b["j"])==(1,2),"Wrong stages")
            closure([a["seconds"],b["seconds"],-r["dt_s"]],r["dt_s"])
            closure([a["line"],b["line"],-float(s["held_erg"])],abs(float(s["held_erg"])))
            budget = {k:float(s[k]) for k in ("time_s","time_lo_s","accepted_newton","gmres","transfers",
                      "rejected_newton","rejected_error","dE_tot","flux_work","src_net","escaped_erg","held_erg")}
            result.append(dict(**p,**budget,offset=offset,native=n["imbalance"],native_dE=n["dE_tot"],
                               native_flux=n["flux_work"],actual=a["actual"]+b["actual"],outer=a["outer"]+b["outer"],
                               outer_abs=a["outer_abs"]+b["outer_abs"],rad_peak=r["relative"],
                               rad_shell=r["shell"],rad_group=r["group"]))
        check(next(stages,None) is None,"Extra stages")
        _,t,final = read(file,precise=True)
        check(t==stop and initial["r"]==baseline["r"]==final["r"],"Grid or clock changed")
        for key in ("T","rho","u","x_chem","Y_nuc","E","F","h2_pops"):
            tail = {"rho":"rho_lo","E":"radiation_lo"}.get(key)
            low = (baseline[tail],final[tail]) if tail else None
            profiles.append(dict(path=name,time_lo_s=t[1],
                                 **differences(t[0],key,baseline[key],final[key],low)))
    out.mkdir()
    save(out/"steps.csv",result)
    save(out/"profiles.csv",profiles)


def verified_groups(data):
    groups = {}
    for r in records(data):
        name = r.pop("path")
        check(name in ("control","split","paired","group2"),"Unknown trial")
        row = {k:float(v) for k,v in r.items()}
        check(all(map(isfinite,row.values())),"Nonfinite comparison")
        check(row["reported"]==row["dE_tot"]+row["flux_work"]-row["src_net"],"Changed ledger")
        shift = row["offset"]*row["mass_gap_g"] if name!="control" else 0.
        check(row["reported"]+shift==row["original"],"Missing mass correction")
        check(row["original"]+row["correction"]==row["wide"],"Wrong wide correction")
        check(row["correction"]==row["native_gap" if name=="control" else "shifted_gap"],"Wrong zero")
        check(row["native_dE"]+row["native_flux"]-row["src_net"]==row["native"],"Changed native ledger")
        scale = fsum(abs(row[k]) for k in ("dE_tot","flux_work","native_dE","native_flux","src_net"))
        closure([row["native"],row["native_gap"],-row["wide"]],scale)
        groups.setdefault(name,[]).append(row)
    return groups


def summarize(data):
    groups = verified_groups(data)
    check("control" in groups and "split" in groups,"Missing control or trial")
    reference = groups["control"]
    scale = fsum(abs(r[k]) for r in reference for k in ("dE_tot","flux_work","src_net"))
    for name,group in groups.items():
        check([r["step"] for r in group]==list(range(624,624+len(group))),"Missing step")
        check(time(group[-1])==time(reference[-1]),"Unmatched final time")
        check(all(r["dt_s"]>0 for r in group),"Invalid timestep")
        for a,b in zip(group,group[1:]):
            closure([float(time(b)-time(a)),-b["dt_s"]],b["dt_s"])
        def total(k):
            return fsum(r[k] for r in group)
        def gross(k):
            return fsum(abs(r[k]) for r in group)
        closure([total("dt_s"),-fsum(r["dt_s"] for r in reference)],total("dt_s"))
        peak = max(group,key=lambda x:x["rad_peak"])
        yield dict(path=name,steps=len(group),seconds=total("dt_s"),newton=total("accepted_newton"),
                   gmres=total("gmres"),transfers=total("transfers"),
                   rejects=total("rejected_newton")+total("rejected_error"),
                   original=total("original"),original_abs=gross("original"),wide=total("wide"),
                   wide_abs=gross("wide"),wide_relative=gross("wide")/scale,
                   correction=total("correction"),correction_abs=gross("correction"),
                   native_abs=gross("native_gap"),shifted_abs=gross("shifted_gap"),
                   isotope=total("isotope"),isotope_abs=gross("isotope"),
                   outer=total("outer"),outer_abs=total("outer_abs"),mass_gap_g=total("mass_gap_g"),
                   peak_dY=max(r["peak_dY"] for r in group),peak_dX=max(r["peak_dX"] for r in group),
                   precision=total("precision"),iso_precision=total("iso_precision"),
                   rad_peak=peak["rad_peak"],rad_shell=peak["rad_shell"],rad_group=peak["rad_group"])


if __name__=="__main__":
    if len(sys.argv)==3:
        save(Path(sys.argv[2]),summarize(Path(sys.argv[1])))
    else:
        root,work,probes,out = map(Path,sys.argv[1:5])
        collect(root,work,probes,out,sys.argv[5:])
        save(out/"summary.csv",summarize(out/"steps.csv"))
