"""Check the coupled, process-local non-IR correction against the Run 60 archive."""
import math
from pathlib import Path
import subprocess
import sys

from check_radiation_trace import B, C2, GAMMA, budget, check_stage, rows, save
from cloud_prefix import pinned_provenance
from compare_cloud_states import compare


def changes(folder,guarded):
    attempted = rows(folder/"corrections.csv")
    accepted = [r for r in attempted if r["accepted"]=="true"]
    for row in accepted:
        assert row["same"]=="true" and int(row["count"])>0
        assert float(row["dmax"])+float(row["change"]) <= float(row["tol"]) == 1e-6
        assert 0<=float(row["merit"]) <= float(row["cap"])
        if guarded:
            assert max(float(row["change"]),float(row["merit"]))<=float(row["tr"])
        assert 0<=float(row["proposed"])<float(row["start"])
    return len(attempted),len(accepted)


def summary(path,arm,reference,rad_ref,guarded=False):
    info, = rows(path/"substeps.csv")
    rad, = rows(path/"radiation.csv")
    dt = float(info["dt_used"])
    step = info["step"]
    assert step==reference["step"]==rad["step"] and info["mode"]=="trbdf2"
    assert dt==float(reference["dt_s"])==float(rad["dt_s"])
    assert all(info[key]==reference[key] for key in ("time_s","time_lo_s","rejected_error","rejected_newton"))
    assert info["rejected_error"]==info["rejected_newton"]=="0"
    if arm=="control":
        assert info["gmres"]==reference["gmres"] and info["niters"]==reference["newton"]
        assert all(rad[k]==v for k,v in rad_ref.items())
        tried = accepted = 0
    else:
        tried,accepted = changes(path,guarded)
    parts = ("tr","bdf")
    stages = [check_stage(path,part,dt,1e-6) for part in parts]
    assert all(float(rad[k])==v for k,v in budget(stages,"reported").items())
    assert all(meta["different"]==0 for _,_,meta,_ in stages)
    lines = rows(path/"line-closure.csv")
    assert [line["part"] for line in lines]==list(parts)
    for line in lines:
        assert line["step"]==step
        assert 0<=max(float(line[k]) for k in ("thermal","relative"))<=float(line["limit"])==1e-6
    def energy(field):
        return dt*(GAMMA*(1+B)*float(lines[0][field])+C2*float(lines[1][field]))
    assert energy("escaped")==float(info["escaped_erg"])
    assert float(info["dE_tot"])+float(info["flux_work"])-float(info["src_net"])==float(info["imbalance"])
    thermal = rows(path/"thermal.csv")
    assert [int(r["k"]) for r in thermal]==list(range(1,1+len(stages[1][3]["T"])))
    gas = math.fsum(h*abs(float(r[part])) for part,(_,h,_,_) in zip(parts,stages) for r in thermal)
    # Tracer residual integrated at fixed history. It excludes the separate
    # mass equation. The two species have different abundance denominators.
    species = [rows(path/(part+"-species.csv")) for part in parts]
    for data,(radiation,h,meta,state) in zip(species,stages,strict=True):
        assert len(data)==2*len(state["T"])
        for j,r in enumerate(data):
            k,s = divmod(j,2)
            assert (int(r["shell"]),r["species"])==(k+1,("H2","HD")[s])
            assert float(r["x"])==state[("x_chem_2","x_chem_6")[s]][k]
            assert float(r["reported"])==float(r["newton"])
            assert float(r["theta"])==radiation[0]["theta"] and float(r["dt"])==radiation[0]["dt"]
            assert float(r["tr"])==float(meta["tr"])
            assert abs(float(r["newton"]))/(float(r["scale"]) or 1.)*float(r["weight"])<=float(meta["tr"])
    def fraction(s):
        return math.fsum(stage[1]*float(data[s]["reported"]) for data,stage in zip(species,stages)) / float(species[1][s]["new_mass"])
    return dict(step=step,arm=arm,dt_s=dt,newton=info["niters"],gmres=info["gmres"],
                gas_solves=sum(int(r["solves"]) for r in lines),tried=tried,accepted=accepted,
                err_est=info["err_est"],max_norm=max(float(stage[2]["tr"]) for stage in stages),
                relative=max(float(r["relative"]) for r in lines),thermal=max(float(r["thermal"]) for r in lines),
                escaped_erg=energy("escaped"),held_erg=energy("held"),imbalance_erg=info["imbalance"],
                absolute_material_erg=gas,absolute_erg=rad["absolute_erg"],signed_erg=rad["signed_erg"],
                tracer_H2=fraction(0),tracer_HD=fraction(1))


def audit(root,prefix,pair,out,steps,guarded=False):
    pinned_provenance(root,prefix/"prefix.sha256",{x for k in steps for x in (k-1,k)})
    solver = {r["step"]:r for r in rows(prefix/"solver.csv")}
    energy = {r["step"]:r for r in rows(prefix/"radiation_budget.csv")}
    totals,profiles = [],[]
    for k in steps:
        step = str(k)
        ref = root/"ck"/f"ck_{k:09d}.h5"
        subprocess.run(["h5diff","-q",ref,pair/"control"/step/"bins-1.h5"],check=True)
        for arm in ("control","trial"):
            totals.append(summary(pair/arm/step,arm,solver[step],energy[step],guarded))
        profiles.extend(dict(step=step,**r) for r in compare(ref,pair/"trial"/step/"bins-1.h5"))
    out.mkdir()
    save(out/"work.csv",totals)
    save(out/"profiles.csv",profiles)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    guarded = sys.argv[-1]=="--guarded"
    audit(*map(Path,sys.argv[1:5]),list(map(int,sys.argv[5:-1] if guarded else sys.argv[5:])),guarded)
