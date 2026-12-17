"""Compare fixed physical intervals on the original and gas-checked solvers."""
import csv
import math
from pathlib import Path
import subprocess
import sys

from check_native_cloud_lw import read, require
from cloud_prefix import clock_after, pinned_provenance
from compare_cloud_states import read as state, checkpoint_config
from lw_budget import band

GAMMA = 2-math.sqrt(2)
B = (1-GAMMA)**2/(GAMMA*(2-GAMMA))
C2 = (1-GAMMA)/(2-GAMMA)
STAGES = (("tr",GAMMA,1+B), ("bdf",C2,1.))


def stage_energy(scales, powers, count, dt):
    """Use actual held energy rows, never reconstruct them from a refreshed field."""
    values = []
    for (name,h,weight) in STAGES:
        for k in range(1,count+1):
            seconds,energy = scales[name,k]
            power = powers[name,k]
            require(seconds == h*dt and 0 < energy < math.inf and math.isfinite(power),
                    "Bad stage duration or shell data")
            values.append((power*seconds*weight,abs(power)*seconds/energy,k,name))
    require(len(scales)==len(powers)==len(values), "Extra shell data")
    _,peak,k,name = max(values,key=lambda row:row[1])
    return math.fsum(row[0] for row in values),peak,k,name


def ledger(e, signed, lines, dt, tol):
    require([r["part"] for r in lines]==["tr","bdf"], "Missing line stage")
    for r in lines:
        require(all(0<=float(r[key])<=tol for key in ("relative","thermal")), "Line failure")
    for key in ("held","escaped"):
        a,b = (float(r[key]) for r in lines)
        require(dt*(GAMMA*(1+B)*a+C2*b)==float(e[key+"_erg"]), "Line quadrature")
    require(float(e["dE_tot"])+float(e["flux_work"])-float(e["src_net"])==float(e["imbalance"]),
            "Inconsistent energy ledger")
    return dict(imbalance=float(e["imbalance"]), flux_work=float(e["flux_work"]),
                escaped=float(e["escaped_erg"]),line=float(e["escaped_erg"])-float(e["held_erg"]),
                radiation=float(signed))


def records(path,bins):
    return [r for r in read(path) if int(r["bins"])==bins]


def audit(root,step,checked=False):
    run = root/f"step{step}"
    seed = run/"seed"
    sub = run/("checked-subdivide" if checked else "subdivide")
    reference = run/("checked-subdivide" if step==107 else "subdivide")
    for path in (seed,root/"z86-collapse"):
        pinned_provenance(path,run/"inputs.sha256",[step-1,step])
    expected = run/"checked/end.h5" if checked else seed/f"ck/ck_{step:09d}.h5"
    subprocess.run(["h5diff","-q",expected,sub/"bins-1.h5"],check=True)
    header,start,initial = state(seed/f"ck/ck_{step-1:09d}.h5",precise=True)
    cfg = checkpoint_config(header)
    tol = cfg["solver"]["h2_coupling_tol"]
    count = len(initial["T"])
    group,factor = band(cfg["radiation"]["edges_ev"])
    require(count==86 and cfg["radiation"]["matched_ir"] and group==3,"Unexpected model")
    end_header,stop,ref = state(reference/"bins-4.h5",precise=True)
    require(header==end_header and initial["r"]==ref["r"], "Changed model or mesh")
    duration = float(read(sub/"substeps.csv")[0]["dt_used"])
    require(clock_after(start,duration)==stop,"Wrong target")
    for bins in (1,2,4):
        energy, peaks = [], []
        work = newton = 0
        cost, stages, radiation, lines, thermal, acoustic = [
            records(sub/(key+".csv"),bins) for key in
            ("substeps","stage-energy","radiation","line-closure","thermal","scales")]
        accepted = len(cost)
        require(accepted>=bins and len(lines)==2*accepted and
                len(thermal)==accepted*count and len(acoustic)==2*accepted*count,"Unexpected substeps")
        now = start
        target_bin = 1
        retries = 0
        for seq,(c,e,r) in enumerate(zip(cost,stages,radiation,strict=True),1):
            dt = float(c["dt_used"])
            require(now==(float(c["from_s"]),float(c["from_lo_s"])) and
                    dt==float(e["dt_used"])==float(r["dt_s"]) and
                    target_bin==int(c["bin"])==int(e["bin"])==int(r["bin"]) and
                    seq==int(e["seq"]) and c["mode"]=="trbdf2" and dt>0,
                    "Unexpected time subdivision")
            retries += int(c["rejected_newton"])+int(c["rejected_error"])
            now = clock_after(now,dt)
            # A rejected step can split an interval. Require each prescribed
            # target to be reached exactly, including its low clock component.
            goal = clock_after(start,duration*(target_bin/bins))
            require(now==(float(c["time_s"]),float(c["time_lo_s"])) and now<=goal and
                    goal==(float(c["target_s"]),float(c["target_lo_s"])), "Inexact time")
            pair=lines[2*seq-2:2*seq]
            require(all(int(s["bin"])==target_bin for s in pair), "Line stage out of order")
            if now==goal:
                target_bin += 1
            energy.append(ledger(e,r["signed_erg"],pair,dt,tol))
            scales = {(v["part"],int(v["k"])):(float(v["dt"]),float(v["energy"]))
                      for v in acoustic if int(v["seq"])==seq}
            powers = {(part,int(v["k"])):float(v[part]) for v in thermal
                      if int(v["seq"])==seq for part in ("tr","bdf")}
            peaks.append(stage_energy(scales,powers,count,dt))
            work += int(c["gmres"])
            newton += int(c["niters"])
        require(now==stop and target_bin==bins+1, "Wrong refined clock")
        saved = sub/f"bins-{bins}.h5"
        if checked:
            require(all(row[1]<=cfg["solver"]["newton_tol"] for row in peaks),"Gas check failed")
            if bins==1:
                trial = run/"checked"
                c, = read(trial/"summary.csv")
                require(float(c["dt"])==duration and (float(c["time"]),float(c["time_lo"]))==stop
                        and int(c["gmres"])==work and int(c["niters"])==newton and
                        ledger(c,c["signed_erg"],read(trial/"lines.csv"),duration,tol)==energy[0],
                        "Direct trial differs")
                rows = read(trial/"check.csv")
                require(len(rows)==2*count and scales=={
                    (v["part"],int(v["zone"])):(float(v["seconds"]),float(v["energy"]))
                    for v in rows
                } and powers=={
                    (v["part"],int(v["zone"])):float(v["gas"]) for v in rows
                }, "Different gas rows")
        meta,t,s=state(saved,precise=True)
        require(meta==header and t==stop and s["r"]==initial["r"], "Changed inputs or clock")
        sums={k:math.fsum(d[k] for d in energy) for k in energy[0]}
        gas=math.fsum(row[0] for row in peaks)
        _,peak,k,part=max(peaks,key=lambda row:row[1])
        remain=math.fsum([sums["imbalance"],-gas,-sums["line"],-sums["radiation"]])
        def delta(field):
            return max(abs(x-y) for x,y in zip(s[field],ref[field],strict=True))
        yield dict(step=step,case=("checked-" if checked else "original-")+str(bins),duration_s=duration,
                   accepted=accepted,retries=retries,newton=newton,gmres=work,
                   peak=peak,shell=k,part=part,gas=gas,**sums,
                   remainder=remain,relative=abs(sums["imbalance"]/sums["flux_work"]),
                   T_c=s["T"][0],rho_c=s["rho"][0],x_c=s["x_chem_2"][0],
                   max_dT=delta("T"),max_dx=delta("x_chem_2"),
                   central_drho_rel=abs(s["rho"][0]/ref["rho"][0]-1),
                   lw_delta_dt=duration*factor*delta("E_3"))


if __name__=="__main__":
    data=[r for step,checked in ((107,False),(107,True),(155,False))
          for r in audit(Path(sys.argv[1]),step,checked)]
    out=csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    out.writeheader()
    out.writerows(data)
