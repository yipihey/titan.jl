"""Step 1652. Verify all three trajectories and separate temperature from heat transport."""
from itertools import groupby
from math import fsum, isfinite
from pathlib import Path
import sys
import tomllib

from check_central_energy import audit as energy, B_BDF, STAGES
from check_formation_transport import closure
from check_formation_work import gravity_work
from check_hot_background import fluxes
from check_ion_dynamics import tractions
from check_precision_retry import audit as accepted, check_samples
from cloud_binding import CHI_H, M_H
from cloud_centre import M_SUN
from cloud_chemistry import D0_H2
from cloud_ledger_balance import consistent, rows
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, shell_volume
from compare_projection_window import records, save
from force_window import G

BINS = (1, 2, 4)
SHELLS = range(19, 27)
GROUPS = range(1, 7)
START = 1651


def mechanics(old,mid,end,hydro,halo,stages):
    """Recover face work from the states independently of the energy row."""
    check(hydro["cq1"]==0 and hydro["compatible_gravity_work"],"Unexpected work model")
    r = old["r"]
    check(r==mid["r"]==end["r"] and r[0]==0,"Expected a regular fixed grid")
    for j,s in enumerate((mid,end),1):
        def value(field,i):
            return (s[field][i]+old[field][i])/2 if j==1 else s[field][i]
        cells = {i:dict(radius_cm=r[i],mass_sun=value("m",i)/M_SUN,u_cm_s=value("u",i),
                        rho=value("rho",i-1)) for i in range(1,len(r))}
        faces = list(gravity_work(cells,halo,max(SHELLS)))
        for k in SHELLS:
            row = stages[j,k]
            a,b = r[k-1:k+1]
            u,v = value("u",k-1),value("u",k)
            lo,hi,_,_ = tractions(hydro,a,b,u,v,cells[k]["rho"],outer=False)
            closure([lo*u,-hi*v,-float(row["visc"])],abs(lo*u)+abs(hi*v))
            face = faces[k-1]
            closure([face.rate,-float(row["flow_out"])],abs(face.rate))
            closure([faces[k-2].rate,-float(row["flow_in"])],abs(faces[k-2].rate))
            # Stage two uses an extrapolated BDF mass. Restore the
            # quadratic increment of self-binding energy at fixed radii.
            quadratic = 0.
            if j==2:
                def change(i):
                    return end["m"][i]-(mid["m"][i]+B_BDF*(mid["m"][i]-old["m"][i]))
                quadratic = -G/2*float(row["rate"])*(change(k-1)/a+change(k)/b)
            closure([face.correction,quadratic,-float(row["gravity"])],
                    face.scale+abs(quadratic)+abs(float(row["storage"])))
            yield k,float(row["h"])*float(row["weight"]),face.transport,face.potential,quadratic


def verify_steps(folder,n,initial,dt,cfg,halo,stages):
    rtol = cfg["solver"]["dterr_rtol"]
    work = {k:[] for k in SHELLS}
    old = initial
    limits = []
    traces = groupby(records(folder/"peaks.csv"),lambda p:int(p["step"]))
    families = {"E","T","rho","u","w","x","y"} | {f"E{g}" for g in GROUPS}
    budgets = rows(folder/"radiation.csv")
    for i,row,(step,block),budget in zip(range(1,n+1),records(folder/"sequence.csv"),
                                          traces,budgets,strict=True):
        check(int(row["step"])==step==START+i and int(row["goal"])==i and
              int(row["rejected_newton"])==int(row["rejected_error"])==0 and
              float(row["dt_s"])==dt/n, "Wrong subdivision")
        mid = read(folder/f"tr-{step}.h5")[2]
        end = read(folder/f"trial-{step}.h5")[2]
        block_rows = {(int(r["j"]),int(r["k"])):r for r in stages if int(r["i"])==i}
        for k,h,*terms in mechanics(old,mid,end,cfg["hydro"],halo,block_rows):
            work[k].append([h*x for x in terms])
        # The denominator includes ALL groups in the selected shell.
        # The reported group is the shell's largest contributor.
        k = int(budget["shell"])
        check(1<=k<=len(end["T"]) and budget["step"]==step and budget["dt_s"]==dt/n
              and budget["group"] in GROUPS, "Unmatched radiation summary")
        volume = shell_volume(*end["r"][k-1:k+1])
        stored = volume*fsum(end[f"E_{g}"][k-1] for g in GROUPS)
        consistent(stored,budget["energy_erg"],stored,len(GROUPS)+1)
        check(budget["relative"]==budget["gross_erg"]/budget["energy_erg"] and
              0<=budget["gross_erg"]<=budget["absolute_erg"], "Wrong radiation ratio")
        samples = list(block)
        values = {r["family"]:r for r in samples}
        peak = max(samples,key=lambda p:float(p["value"]))
        check(len(samples)==len(families) and set(values)==families and
              peak["value"]==row["err_est"] and all(
                  r["emax"]==peak["value"] and float(r["rtol"])==rtol and
                  float(r["dt"])==dt/n and float(r["emax"])<=float(r["limit"])==1.2
                  for r in samples), "Estimator mismatch")
        check_samples(values,rtol,old,end,mid)
        limits.append(dict(n=n,i=i,dt_s=dt/n,family=peak["family"],location=peak["k"],
                           component=peak["component"],score=peak["value"],
                           temperature=values["T"]["value"],radiation=values["E"]["value"],
                           LW=values["E3"]["value"],newton=row["accepted_newton"],
                           gmres=row["gmres"],imbalance_erg=row["imbalance"],
                           escaped_erg=row["escaped_erg"],held_erg=row["held_erg"],
                           gross_rad_erg=budget["absolute_erg"],peak_shell=k,
                           peak_group=int(budget["group"]),peak_ratio=budget["relative"]))
        old = end
    return old,limits,work


def band_integrals(stages,bands):
    # Signed gain into gas, gain inferred from transport and storage,
    # and the difference left in each radiation equation.
    keys = ("exchange","transport","residual")
    terms = {}
    for s in stages:
        dt = float(s["weight"])*float(s["h"])
        sums = {key:[] for key in keys}
        for g in GROUPS:
            b = next(bands)
            check(b["g"]==g and all(b[key]==int(s[key]) for key in ("n","i","j","k"))
                  and b["exchange"]-b["transport"]==b["residual"], "Unmatched band")
            for key in sums:
                sums[key].append(b[key])
                terms.setdefault((int(s["k"]),g,key),[]).append(dt*b[key])
        for key, field in zip(sums,("exchange","radiation","rad_defect"),strict=True):
            consistent(fsum(sums[key]),float(s[field]),fsum(map(abs,sums[key])),len(GROUPS))
        gas,combined,defect = (float(s[q]) for q in ("gas","combined","rad_defect"))
        check(gas==combined-defect,"Incorrect split of the combined thermal row")
    for k in SHELLS:
        for g in GROUPS:
            yield dict(k=k,g=g,**{key:fsum(terms[k,g,key]) for key in keys},
                       gross_residual=fsum(map(abs,terms[k,g,"residual"])))


def hydrogen(state,k):
    # Specific energies relative to neutral atomic hydrogen. An H2
    # fraction counts hydrogen nuclei, two per molecule.
    nuclei = (state["Y_nuc_1"][k]+2*state["Y_nuc_2"][k])/M_H
    return (nuclei*state["x_chem_1"][k]*CHI_H,
            -nuclei*state["x_chem_2"][k]*(D0_H2/2))


def assemble(root,trial,probe,*,control=None):
    paired = (control or trial)/"n1"
    accepted(root,paired/"peaks.csv","accepted")
    check(list(records(root/"pin/radiation_budget.csv"))==list(records(paired/"radiation.csv")),
          "Changed original radiation budget")
    cfg = tomllib.loads((root/"config.toml").read_text())
    halo = tomllib.loads((root/"boundary.toml").read_text())["ext_halo"]
    initial = read(checkpoint(root,START))[2]
    step, = records(root/"pin/solver.csv")
    dt = float(step["dt_s"])
    blocks = groupby(records(probe/"stages.csv"),lambda r:int(r["n"]))
    bands = iter(rows(probe/"bands.csv"))
    eos = iter(rows(probe/"eos.csv"))
    ir = iter(fluxes(probe/"infrared.csv",list(BINS),dict(radius_cm=initial["r"][-1])))
    integrated,groups,scores,states = [],[],[],{}
    for n,(level,block) in zip(BINS,blocks,strict=True):
        folder = trial/f"n{n}"
        stages = list(block)
        check(level==n and all(r["mode"]=="cloud" for r in stages),"Unexpected stage grid")
        last,limits,work = verify_steps(folder,n,initial,dt,cfg,halo,stages)
        states[n] = last
        scores.extend(limits)
        for _ in range(n):
            for fraction,weight in STAGES:
                check(next(ir)["seconds"]==fraction*(dt/n)*weight,"IR quadrature mismatch")
        groups.extend(dict(n=n,**b) for b in band_integrals(stages,bands))
        endpoints = {int(s["k"]):s for s in stages if int(s["i"])==n and s["j"]=="2"}
        for b in energy(trial,"cloud",n,iter(stages),shells=SHELLS,folder=folder,
                        window=root,first=START,control=paired):
            k = b["k"]
            r = next(eos)
            end = endpoints[k]
            check((r["n"],r["k"],r["T0"],r["T1"])==(n,k,initial["T"][k-1],last["T"][k-1])
                  and (r["initial"],r["final"])==(float(end["E0"]),float(end["e"])),
                  "Unmatched endpoint EOS")
            mass = float(end["mass"])
            # These are alternative fixed-background EOS evaluations.
            # Neither includes advected energy or presumes pressure equilibrium.
            t0 = mass*(r["heated"]-r["initial"])
            t1 = mass*(r["final"]-r["cooled"])
            hp0,h20 = hydrogen(initial,k-1)
            hp1,h21 = hydrogen(last,k-1)
            transport,potential,quadratic = map(fsum,zip(*work[k],strict=True))
            integrated.append(dict(**b,T0=r["T0"],mass_g=mass,temp_initial_erg=t0,
                                  gravity_transport=transport,gravity_potential=potential,
                                  gravity_quadratic=quadratic,
                                  temp_final_erg=t1,ion_erg=mass*(hp1-hp0),
                                  dissociation_erg=mass*(h21-h20),xHp=last["x_chem_1"][k-1],
                                  xH2=last["x_chem_2"][k-1]))
    check(all(next(it,None) is None for it in (bands,eos,ir)), "Unexpected additional rows")
    return integrated,groups,scores,states


def differences(states):
    for a,b in ((1,2),(2,4),(1,4)):
        for field in ("T","rho","x_chem_1","x_chem_2","x_chem_3","u","w","E_1","E_2","E_3"):
            diff = [x-y for x,y in zip(states[a][field],states[b][field],strict=True)]
            i = max(range(len(diff)),key=lambda j:abs(diff[j]))
            check(all(map(isfinite,diff)), "Invalid endpoint")
            yield dict(coarse=a,fine=b,field=field,index=i+1,delta=diff[i],at24=diff[23])


def main(root,trial,probe,out,*,control=None):
    integrated,groups,scores,states = assemble(root,trial,probe,control=control)
    out.mkdir()
    save(out/"shells.csv",integrated)
    save(out/"groups.csv",groups)
    save(out/"limits.csv",scores)
    save(out/"differences.csv",differences(states))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
