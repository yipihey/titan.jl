"""Test timestep sensitivity of an interval of strong ionization in Run 100."""
from fractions import Fraction
from math import fsum, log1p, pi
from pathlib import Path
import subprocess
import sys
import tomllib

from check_cloud_error import coordinate, estimate, split_winner
from check_hot_background import A_RAD, C, YEAR, fluxes
from check_precision_storage import samples, storage_stats
from check_radiation_trace import B, C2, GAMMA
from cloud_centre import M_SUN
from cloud_common_time import clock, history, time
from cloud_ledger_balance import consistent, rows as numeric_rows
from cloud_prefix import clock_after, pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, shell_volume, checkpoint_config
from compare_projection_window import records, save

START, END = 1021, 1024
PARTS = (1, 2, 4)


def gain(before, after, shells):
    total = Fraction()
    for i in range(shells):
        change = sum(Fraction(after[key][i])-Fraction(before[key][i]) for key in ("rho","rho_lo"))
        total += change*Fraction(shell_volume(*before["r"][i:i+2]))
    return float(total/Fraction(M_SUN))


def controller(p, row, peaks, states, rtol):
    terms = {r["family"]:r for r in peaks}
    expected = {"T","rho","u","w","x","y","E",*(f"E{i}" for i in range(1,7))}
    check(len(peaks)==len(expected) and terms.keys()==expected, "Incomplete error trace")
    for name,r in terms.items():
        estimate(r)
        check(r["step"]==row["step"] and r["dt"]==row["dt_s"] and float(r["rtol"])==rtol
              and r["emax"]==row["err_est"] and float(r["emax"])<=float(r["limit"]),
              "Inconsistent controller record")
        if name.startswith("E"):
            check(name in ("E","E"+r["component"]),"Wrong band")
            r = dict(r,family="E")
        for key,s in zip(("before","mid","after"),states,strict=True):
            check(float(r[key])==coordinate(r,s),f"Wrong {name} {key} at {row['step']}")
    peak = max(peaks,key=lambda r:float(r["value"]))
    check(peak["value"]==row["err_est"] and terms["x"]["component"]=="1"
          and float(terms["x"]["scale"])==0.05, "Unexpected leading species or error")
    split = split_winner(dict(peak,attempt=1,accepted=True))
    return dict(parts=p,step=row["step"],dt_s=row["dt_s"],winner=peak["family"],
                component=peak["component"],shell=peak["k"],peak=peak["value"],
                log_term=split.get("log_term",""),stage_term=split.get("stage_term",""),
                T=terms["T"]["value"],proton=terms["x"]["value"],IR=terms["E1"]["value"],
                LW=terms["E3"]["value"])


def agreement(k,p,a,b,rtol):
    for key,offset in (("T",0.),("rho",0.),("x_chem_1",0.05),("x_chem_2",0.05),
                       ("u",None),("E_1",None),("E_3",None),("F_1",None)):
        # Compare unweighted absolute changes for signed or radiation fields.
        # For velocity and flux use the outer face of the numbered shell.
        face = key in ("u","F_1")
        x,y = a[key][int(face):],b[key][int(face):]
        delta = [l-r for l,r in zip(x,y,strict=True)]
        norm = delta if offset is None else [log1p(d/(v+offset))/rtol for d,v in zip(delta,y,strict=True)]
        i = max(range(len(norm)),key=lambda j:abs(norm[j]))
        yield dict(endpoint=k,parts=p,field=key,shell=i+1,coarse=x[i],fine=y[i],delta=delta[i],
                   scaled=norm[i] if offset is not None else "",delta19=delta[18],fine19=y[18],
                   scaled19=norm[18] if offset is not None else "")


def internal_flux(p,stages,faces,duration):
    for j in range(100):
        column = faces[j::100]
        def average(key):
            return fsum(x[key]*z["seconds"] for x,z in zip(column,stages,strict=True))/duration
        radius = column[0]["r"]
        yield dict(parts=p,face=j+2,r_cm=radius,comoving=average("comoving"),angular=average("angular"),
                   net=average("net"),net_erg=4*pi*radius**2*duration*average("net"),
                   min_ratio=min(x["ratio"] for x in column),min_weight=min(x["weight"] for x in column),
                   max_weight=max(x["weight"] for x in column))


def report(root,data,out,*,joint=False):
    pinned_provenance(root,root/"pin/prefix.sha256",range(START,END+1))
    states,costs = history(root/"pin")
    header,t0,s0 = read(checkpoint(root,START),precise=True)
    cfg = checkpoint_config(header)
    rtol = cfg["solver"]["dterr_rtol"]
    bc = tomllib.loads((root/"boundary.toml").read_text())
    check(t0==clock(states[START]) and len(s0["T"])==101 and s0["r"][0]==0.
          and cfg["mesh"]["mode"]=="eulerian" and cfg["mesh"]["geometry"]=="spherical"
          and bc["rad_outer"]=="cmb" and bc["T_rad_outer"]==cfg["radiation"]["t_cmb"]==54.5,
          "Wrong grid, clock or boundary")
    bath = A_RAD*bc["T_rad_outer"]**4
    radius = s0["r"][-1]
    sequences = {p:list(records(data/str(p)/"sequence.csv")) for p in PARTS}
    surface = fluxes(data/"surface.csv",PARTS,dict(radius_cm=radius),
                     counts={p:len(seq) for p,seq in sequences.items()})
    bands = list(numeric_rows(data/"bands.csv"))
    check(len(bands)==6*len(surface) and cfg["radiation"]["edges_ev"][:2]==[0.7551,11.2],
          "Expected six bands and the standard LW edge")
    for i,z in enumerate(surface):
        for g,q in enumerate(bands[6*i:6*i+6],1):
            check(q["group"]==g and all(q[key]==z[key] for key in ("parts","seq","theta")),
                  "Band order mismatch")
            # Above the LW edge the incoming Planck tail underflows. In
            # the optical bin, the dipole term is below flux precision.
            check(g<3 or q["incident"]==0.,"Unexpected high-energy bath")
            correction = z["u"]*(4*q["incident"]/C+q["pressure"])
            consistent(q["net"],q["comoving"]+correction,abs(q["comoving"])+abs(correction),5)
            if g==1:
                consistent(q["net"],z["net"],abs(z["comoving"]),8)
    duration = float(time(states[END])-time(states[START]))
    flag = next(r for r in states if float(r["has_protostar"]))
    inflow = -4*pi*radius**2*bc["rho_outer"]*bc["u_outer"]*duration/M_SUN
    totals,checks,comparisons,energy,boundary = [],[],[],[],[]
    previous,integrals = {},[]
    faces = list(numeric_rows(data/"faces.csv"))
    check(len(faces)==100*len(surface),"Missing internal faces")
    for i,z in enumerate(surface):
        for j,x in enumerate(faces[100*i:100*i+100],1):
            check(x["face"]==j+1 and x["r"]==s0["r"][j]
                  and all(x[key]==z[key] for key in ("parts","seq","theta")),
                  "Unexpected face or stage")
    for p in PARTS:
        folder = data/str(p)
        seq = sequences[p]
        timing = list(records(folder/"cost.csv"))
        peaks = list(records(folder/"peaks.csv"))
        stages = [s for s in surface if s["parts"]==p]
        edge = [s for s in bands if s["parts"]==p]
        inside = [x for x in faces if x["parts"]==p]
        integrals.extend(internal_flux(p,stages,inside,duration))
        check(len(peaks)==13*len(seq),"Unexpected number of time error records")
        before,old = s0,t0
        goal,goal_start = 1,t0
        for i,(row,cost) in enumerate(zip(seq,timing,strict=True),1):
            k = START+i
            target = START+(goal-1)//p+1
            dt = float(row["dt_s"])
            ref = costs[target-1]
            limit = clock_after(goal_start,float(ref["dt_s"])/p)
            check(int(row["step"])==int(cost["step"])==k and int(row["goal"])==goal
                  and int(row["rejected_newton"])==int(row["rejected_error"])==0
                  and (dt==float(ref["dt_s"])/p or
                       (joint and p==1 and dt==min(float(row["proposal_s"]),float(row["cap_s"])))),
                  "Changed subdivision")
            mid,_,tr = read(folder/f"tr-{k}.h5",precise=True)
            end,t,s = read(folder/f"trial-{k}.h5",precise=True)
            check(mid==end==header and tr["r"]==s["r"]==s0["r"]
                  and t==clock(row)==clock_after(old,dt), "Config, grid or time mismatch")
            if p==1 and not joint:
                subprocess.run(["h5diff","-q",checkpoint(root,k),folder/f"trial-{k}.h5"],check=True)
                check(row["err_est"]==ref["error_estimate"] and float(row["imbalance"])==ref["imbalance"]
                      and float(row["escaped_erg"])==ref["escape"],"Different replay")
            check(old<t<=limit,"Crossed a subdivision")
            if t==limit and goal%p==0:
                check(t==clock(states[target]),"Changed endpoint")
                if p>1:
                    comparisons.extend(agreement(target,p//2,previous[target],s,rtol))
                previous[target] = s
            if t==limit:
                goal,goal_start = goal+1,t
            checks.append(controller(p,row,peaks[13*(i-1):13*i],(before,tr,s),rtol))
            pair = stages[2*i-2:2*i]
            for z,seconds in zip(pair,((1+B)*(GAMMA*dt),C2*dt),strict=True):
                consistent(z["seconds"],seconds,seconds,3)
                check(z["u"]==bc["u_outer"],"Changed inflow")
            check(pair[1]["comoving"]==s["F_1"][-1],"Changed IR boundary flux")
            for j in range(1,101):
                sample = inside[200*(i-1)+j-1]
                final = inside[200*(i-1)+100+j-1]
                check(sample["comoving"]==(before["F_1"][j]+tr["F_1"][j])/2
                      and final["comoving"]==s["F_1"][j],"Incorrect internal IR flux")
            for g,z in enumerate(edge[12*i-6:12*i],1):
                check(z["energy"]==s[f"E_{g}"][-1] and z["comoving"]==s[f"F_{g}"][-1],
                      "Changed outer moments")
            for label,profile in (("tr",tr),("end",s)):
                excess = [fsum((e,-bath,lo))/bath for e,lo in
                          zip(profile["E_1"],profile["ir_lo"],strict=True)]
                boundary.append(dict(parts=p,step=k,state=label,min_K=min(profile["T"]),
                                     min_excess=min(excess),outer_excess=excess[-1]))
            before,old = s,t
        check(goal==p*(END-START)+1 and old==clock(states[END]),"Missing endpoint")
        budget = storage_stats(list(samples(root,folder,data/"wide",seq,start=START)))
        energy.append(dict(parts=p,**budget))
        def total(key):
            return sum(int(r[key]) for r in seq)
        accreted = gain(s0,s,20)
        received = gain(s0,s,101)
        totals.append(dict(parts=p,steps=len(seq),duration_s=duration,
                           since_flag_days=float(time(states[END])-time(flag))/86400,
                           crossing_yr=radius/C/YEAR,incident=stages[0]["incident"],
                           mean_net=fsum(r["energy"] for r in stages)/(4*pi*radius**2*duration),
                           mean_angular=fsum(r["angular"]*r["seconds"] for r in stages)/duration,
                           max_mismatch=max(abs(r["mismatch"]) for r in stages),
                           mean_LW=fsum(q["net"]*z["seconds"] for q,z in
                                        zip(edge[2::6],stages,strict=True))/duration,
                           outward=sum(r["net"]>0 for r in edge),band_samples=len(edge),
                           min_IR_ratio=min(r["min_ratio"] for r in stages),
                           T19_start=s0["T"][18],T19=s["T"][18],
                           proton19_start=s0["x_chem_1"][18],proton19=s["x_chem_1"][18],
                           mass20_msun=accreted,mdot20_msun_yr=accreted*YEAR/duration,
                           mass101_msun=received,inflow_error=(received-inflow)/inflow,
                           H2_escape_erg=fsum(float(r["escaped_erg"]) for r in seq),
                           newton=total("accepted_newton"),gmres=total("gmres"),transfers=total("transfers"),
                           wall_s=fsum(float(r["wall_s"]) for r in timing),
                           compile_s=fsum(float(r["compile_s"]) for r in timing),
                           peak_rss_bytes=max(int(r["peak_rss_bytes"]) for r in timing)))
    out.mkdir()
    for key,rows in (("totals",totals),("controller",checks),("agreement",comparisons),("faces",integrals),
                     ("energy",energy),("background",boundary),("surface",surface),("bands",bands)):
        save(out/(key+".csv"),rows)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Use Python with assertions and supply ROOT TRIALS NEW_OUTPUT")
    report(*map(Path,sys.argv[1:]))
