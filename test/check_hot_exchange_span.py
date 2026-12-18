"""Compare adaptive hot-core trajectories, including failed work, and audit each stage."""
from fractions import Fraction
from math import fsum, pi, ulp
from pathlib import Path
import sys
import subprocess
import tomllib

from check_growth_window import trajectory
from check_compensated_exchange import check_control
from check_hot_ledger import B, check_terms, density_change, group_budget
from check_thermal_grid import lw_history, profiles
from cloud_ledger_balance import consistent, rows
from cloud_prefix import pinned_provenance
from cloud_retry_cost import GAMMA, C2
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, verify_same_start
from compare_projection_window import records, reference_window, save, summary
from refinement_cost import stamp

START, STOP = 1042, 1059
C = 29979245800
N, G = 101, 6


def exact_exchange(row):
    """Reference the stored floating inputs as exact rationals, including the TR mean."""
    x = Fraction(row["energy"]) + Fraction(row["tail"])
    y = Fraction(row["energy"])
    if row["theta"]==0.5:
        x = (x+Fraction(row["prior"])+Fraction(row["prior_tail"]))/2
        y = (y+Fraction(row["prior"]))/2
    k = C*Fraction(row["opacity"])
    j = Fraction(row["emissivity"])
    return float(k*x-j), float(k*y-j)


def budget(data, name, steps, bc, tol):
    folder = data/name
    tables = data/("budget-"+name)
    terms, cells, scales, groups, exchange = (list(rows(tables/(key+".csv"))) for key in
                                              ("terms","shells","scales","groups","exchange"))
    energy, thermal, rad = (list(rows(folder/(key+".csv"))) for key in ("stage-energy","thermal","radiation"))
    count = len(steps)
    check(len(terms)==len(energy)==len(rad)==count and len(cells)==len(scales)==len(thermal)==N*count
          and len(groups)==G*N*count and len(exchange)==2*len(groups),"Incomplete stage data")
    _, _, a = read(folder/"initial.h5",precise=True)
    check(bc["inner_kind"]=="wall" and bc["outer_kind"]=="inflow" and a["r"][0]==0 and
          bc["u_outer"]==a["u"][-1]<0,"Invalid mass boundary")
    inflow = -(4*pi*a["r"][-1]**2)*bc["u_outer"]*bc["rho_outer"]
    bins = STOP-START if name.endswith("-matched") else 1
    for i,(t,e,r,s) in enumerate(zip(terms,energy,rad,steps,strict=True)):
        key = (STOP,bins,i+1)
        def same(row):
            return (row["step"],row["bins"],row["seq"])==key
        dt = float(s["dt_s"])
        check(same(t) and same(e) and e["bin"]==int(s["goal"]) and t["dt_used"]==e["dt_used"]==dt
              and t["imbalance"]==float(s["imbalance"]) and t["escaped_erg"]==float(s["escaped_erg"]),
              "Different accepted step")
        _, _, b = read(folder/f"trial-{s['step']}.h5",precise=True)
        slab = slice(i*N,(i+1)*N)
        cloud = groups[i*N*G:(i+1)*N*G]
        check_terms(t,cells[slab],nz=N)
        stored, incoming = density_change(a,b), Fraction(dt)*Fraction(inflow)
        consistent(float(stored-incoming),t["mass_gap_g"],float(abs(stored)+incoming),10)
        check(all(map(same,cloud)),"Misaligned radiation terms")
        gross = group_budget(cloud,r,a,b)
        consistent(t["radiation"],r["signed_erg"],gross,2*len(cloud))
        for j,(stage,theta,factor,weight) in enumerate((("tr",0.5,GAMMA,1+B),("bdf",1.,C2,1.))):
            duration = weight*(dt*factor)
            for k,(cell,power,scale) in enumerate(zip(cells[slab],thermal[slab],scales[slab],strict=True)):
                check(same(power) and same(scale) and power["k"]==scale["k"]==cell["k"]==k+1
                      and b["T"][k]==cell["T_K"],"Bad shell")
                limit = scale[stage+"_limit"]
                cs = scale[stage+"_cs"]
                check(limit==tol*weight*scale[stage+"_mass"]*(cs*cs) and limit>0,"Wrong gas scale")
                gas = cell[stage+"_gas"]
                combined = scale[stage+"_combined"]
                rad_terms = [v[stage] for v in cloud[k*G:(k+1)*G]]
                raw = duration*power[stage]
                consistent(fsum([gas,*rad_terms]),raw if combined else fsum([raw,*rad_terms]),
                           abs(raw)+abs(gas)+fsum(map(abs,rad_terms)),G+2)
                idx = ((2*i+j)*N+k)*G
                shifts, arithmetic, continuum = [], [], []
                for g,x in enumerate(exchange[idx:idx+G],1):
                    check((x["seq"],x["theta"],x["k"],x["g"])==(i+1,theta,k+1,g),"Bad group")
                    if theta==1:
                        pos = k*G+g-1
                        check((x["energy"],x["tail"])==(b["E"][pos],b["radiation_lo"][pos]),
                              "Changed energy or low word")
                    ref, high = exact_exchange(x)
                    # Removing a positive absorption increment increases the gas residual.
                    measure = duration*x["dm"]/limit
                    shifts.append((x["q"]-x["high"])*measure)
                    arithmetic.extend((abs(x["q"]-ref)*measure,abs(x["high"]-high)*measure))
                    continuum.append(x["q"]*measure)
                yield dict(path=name,step=int(s["step"]),stage=stage,k=k+1,gas=gas/limit,
                           without_tails=fsum([gas/limit,*shifts]),without_g2=gas/limit+shifts[1],
                           group2_shift=shifts[1],max_oracle_error=max(arithmetic),
                           max_exchange=max(map(abs,continuum)),net_erg=fsum([gas,*rad_terms]),
                           mass_gap_g=cell["mass_gap_g"],combined=int(combined))
        a = b


def stage_report(name, samples):
    for step in sorted({s["step"] for s in samples}):
        for stage in ("tr","bdf"):
            q = [s for s in samples if s["step"]==step and s["stage"]==stage]
            check(len(q)==N,"Incomplete stage")
            row = dict(path=name,step=step,stage=stage)
            for field in ("gas","without_tails","without_g2","group2_shift","max_oracle_error"):
                peak = max(q,key=lambda s:abs(s[field]))
                row[field] = peak[field]
                row[field+"_k"] = peak["k"]
            row["over_limit"] = sum(abs(s["without_tails"])>1 for s in q)
            row["over_limit_g2"] = sum(abs(s["without_g2"])>1 for s in q)
            row["outer_gross_erg"] = fsum(abs(s["net_erg"]) for s in q[-10:])
            row["all_gross_erg"] = fsum(abs(s["net_erg"]) for s in q)
            yield row


def verify_restart(data, original):
    root = data/"cloud"
    control = data/"control"
    steps, _ = trajectory(root,control,STOP-1,original[-2],original[-1:])
    check_control(root,control,steps,original[-1:])
    trial = data/"exchange-free"
    resumed = data/"restart"
    for table in ("sequence","radiation"):
        source = list(records(trial/(table+".csv")))[2:]
        after = list(records(resumed/(table+".csv")))
        for i,(a,b) in enumerate(zip(source,after,strict=True)):
            if table=="sequence":
                k = int(a["step"])
                check(k==START+3+i,"Changed restart step")
                subprocess.run(["h5diff","-q",trial/f"trial-{k}.h5",resumed/f"trial-{k}.h5"],check=True)
                # A new line workspace can replace the cached transfer by a solve.
                if i==0:
                    change = int(b["transfers"])-int(a["transfers"])
                    check(change in (0,1) and int(a["reuses"])-int(b["reuses"])==change,
                          "Unexpected recovery of the line cache")
                    b.update(transfers=a["transfers"],reuses=a["reuses"])
            check(a==b,"Restart changed a solver or ledger entry")


def report(data, out, names):
    root = data/"cloud"
    pin = root/"pin"
    pinned_provenance(root,pin/"prefix.sha256",range(START,STOP+1))
    previous = next(iter(records(pin/"diagnostics.csv")))
    original = reference_window(pin,START,STOP,slice_clock=stamp(previous,"time"))
    verify_restart(data,original)
    cfg = tomllib.loads((root/"config.toml").read_text())
    bc = tomllib.loads((root/"boundary.toml").read_text())
    out.mkdir()
    work, exposure, changes, stages, balances, trials = [], [], [], [], [], {}
    timeline = []
    def cost(name, steps):
        work.append(dict(summary(name,steps),
                         newton=sum(int(s.get("accepted_newton",s.get("newton"))) for s in steps),
                         largest_step=max(float(s["dt_s"]) for s in steps)))
        for i,s in enumerate(steps,1):
            timeline.append(dict(path=name,step=int(s["step"]),dt_s=s["dt_s"],
                                 elapsed_s=fsum(float(r["dt_s"]) for r in steps[:i]),
                                 gmres=int(s["gmres"]),iterations=sum(int(r["gmres"]) for r in steps[:i]),
                                 imbalance=float(s["imbalance"]),
                                 gross_erg=fsum(abs(float(r["imbalance"])) for r in steps[:i])))
    cost("original",original)
    exposure.extend(lw_history(root,"original",original,start=checkpoint(root,START)))
    def compare(x, y, left, right, **flags):
        for row in profiles(x,y,**flags):
            changes.append(dict(left=left,right=right,**row))
    for name in names:
        folder = data/name
        physics, schedule = name.split("-")
        check(physics in ("exchange","density") and schedule in ("matched","free"),"Unknown trial")
        start = folder/"initial.h5"
        if physics=="density":
            verify_same_start(data/("exchange-"+schedule)/"initial.h5",start,compensated_density=True)
        else:
            verify_same_start(checkpoint(root,START),start,compensated_exchange=True)
        targets = [stamp(r,"time") for r in original]
        if schedule=="free":
            targets = targets[-1:]
        steps, path = trajectory(root,folder,START,previous,original,anchor=start,targets=targets)
        trials[name] = path
        cost(name,steps)
        exposure.extend(lw_history(root,name,steps,folder,start=start))
        samples = list(budget(data,name,steps,bc,cfg["solver"]["newton_tol"]))
        stages.extend(stage_report(name,samples))
        for t in rows(data/("budget-"+name)/"terms.csv"):
            balances.append(dict(path=name,**t))
        if physics=="exchange":
            compare(checkpoint(root,STOP),path,"original",name,compensated_exchange=True)
        else:
            compare(trials["exchange-"+schedule],path,"exchange-"+schedule,name,compensated_density=True)
        if schedule=="free" and physics+"-matched" in trials:
            compare(trials[physics+"-matched"],path,physics+"-matched",name)
    for table,dataset in (("work",work),("timeline",timeline),("exposure",exposure),("profiles",changes),
                          ("stages",stages),("balances",balances)):
        save(out/(table+".csv"),dataset)


if __name__=="__main__":
    report(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:] or
           ("exchange-matched","density-matched","exchange-free","density-free"))
