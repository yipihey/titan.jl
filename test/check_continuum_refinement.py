"""Compare exact-time replays and propagate the signed continuum defects.

Offline response only. Hold material state, coefficients, line sources,
advection, pressure work and face fluxes fixed at their recorded values.
Solve for changes in group energy (erg) due to storage and absorption.
"""
from math import fsum, isfinite, pi
from pathlib import Path
import subprocess
import sys

from check_accepted_exchange import accepted_stages, signed_gas
from check_hot_background import C
from check_precision_defect import report
from check_radiation_trace import B, C2, NG
from cloud_spectrum import checkpoint
from compare_cloud_states import read
from compare_projection_window import records, save


def response(prior, defect, depth, theta):
    """Stored energy shift and extra gas heating, both in erg.

    For stage length h, defect = h R and depth = h c κ dm / V.
    The energy shift x solves x - prior + Q = -defect, where
    Q = depth * ((1 - theta) * prior + theta * x). Evaluate Q
    directly to avoid summing nearly opposite TR endpoints at high depth.
    """
    denom = 1 + theta*depth
    shift = ((1 - (1-theta)*depth)*prior - defect)/denom
    heat = depth/denom*(prior-theta*defect)
    return shift,heat


def stage_response(cell,previous):
    """One shell, all continuum groups. Keep weak bands visible individually."""
    first = cell[0]
    h,theta = first["dt"],first["theta"]
    shifts,heats,fractions = [],[],[]
    for r,old in zip(cell,previous,strict=True):
        z = h*C*r["kap"]*r["dm"]/r["volume"]
        change,heat = response(old,h*r["power"],z,theta)
        shifts.append(change)
        heats.append(heat)
        fractions.append(change/(r["energy"]*r["volume"]))
    # In combined rows the temperature residual includes the radiation
    # equations. Undo their contribution before applying the change in
    # absorption with the opposite sign to the gas equation.
    scale = first["tol"]*first["dm"]*first["cs"]**2
    prior = signed_gas(cell)
    assert all(map(isfinite,shifts+heats+fractions)) and abs(prior)<=1
    total = first["volume"]*fsum(r["energy"] for r in cell)
    least = min(range(NG),key=fractions.__getitem__)
    largest = max(range(NG),key=lambda i:abs(fractions[i]))
    return shifts,dict(k=int(first["k"]),theta=theta,gas=abs(prior),combined=first["combined"],
        heat_over_tol=fsum(heats)/scale,gas_after=abs(prior-fsum(heats)/scale),
        energy_fraction=fsum(map(abs,shifts))/total,
        max_group=largest+1,max_group_shift=fractions[largest],
        min_energy_ratio=1+fractions[least],min_group=least+1,
        min_masked=bool(cell[least]["masked"]),min_energy=cell[least]["energy"],
        masked=sum(int(r["masked"]) for r in cell),
        **{f"fraction_{g}":v for g,v in enumerate(fractions,1)})


def trace(folder,seq,initial,flux):
    """Carry the BDF2 storage change into the next TR stage on the fixed grid."""
    old = {}
    parts = len(seq)
    previous = initial
    for row,(step,stages,peak) in zip(seq,accepted_stages(folder,parts),strict=True):
        (tr,_,_,_),(end,_,_,state) = stages
        _,_,intermediate = read(folder/f"tr-only-{step}.h5",precise=True)
        assert initial["r"]==state["r"]==intermediate["r"]
        assert [r["energy"] for r in tr]==intermediate["E"]
        # The second stage has length C2*dt. Only use the intermediate
        # checkpoint for fields, as its metadata does not date the stage.
        dt = float(row["dt_s"])
        assert step==int(row["step"]) and end[0]["dt"]==C2*dt
        assert len(intermediate["F"])==len(state["F"])==NG*len(initial["r"])
        flux.append((dt,previous["F"],intermediate["F"],state["F"]))
        previous = state
        for i in range(0,len(tr),NG):
            start = old.get(i,[0.]*NG)
            middle,m = stage_response(tr[i:i+NG],start)
            history = [y+B*(y-x) for x,y in zip(start,middle,strict=True)]
            old[i],e = stage_response(end[i:i+NG],history)
            for item,block in ((m,tr),(e,end)):
                g = peak["group"]
                dominant = block[i+g-1]
                yield dict(parts=parts,step=step,**item,
                    ledger_peak=int(item["k"]==peak["shell"]),ledger_fraction=peak["relative"],
                    ledger_group=g,stiffness=dominant["stiffness"],
                    group_shift=item[f"fraction_{g}"])


def extrema(rows):
    for field in ("gas","gas_after","energy_fraction","heat_over_tol"):
        r = max(rows,key=lambda r:abs(r[field]))
        yield dict(field=field,value=r[field],k=r["k"],step=r["step"],theta=r["theta"])


def physical_peaks(initial,paths,parts,fluxes,locations):
    """Compare actual coupled endpoints at the sites of the largest defects."""
    endpoints = {p:read(paths[str(p)],precise=True)[2] for p in parts}
    for k,g in sorted(locations):
        j = NG*(k-1) + g-1
        fine = endpoints[parts[-1]]
        for p,x in endpoints.items():
            def transported(i):
                # Comoving flux contribution only, positive outward.
                area = 4*pi*initial["r"][i//NG]**2
                return area*fsum(dt*((1-C2)*(a[i]+b[i])/2+C2*c[i])
                                 for dt,a,b,c in fluxes[p])
            delta = fsum((x["E"][j],-fine["E"][j],
                          x["radiation_lo"][j],-fine["radiation_lo"][j]))
            yield dict(k=k,g=g,parts=p,T_K=x["T"][k-1],energy_erg_cm3=x["E"][j],
                       dT_K=x["T"][k-1]-fine["T"][k-1],
                       dE_over_fine=delta/fine["E"][j],
                       inner_erg=transported(j),outer_erg=transported(j+NG))


def analyze(root,data,out,finish):
    return replay(root,data,out,finish,require_original=True)


def replay(root,data,out,finish,*,require_original):
    parts = (1,2,4)
    # Verify solver clocks, restart from the midpoint, energy ledgers,
    # and profiles at the shared endpoint on all three schedules.
    paths,flux = report(root,data,out,finish-1,parts,span=1,observed=False)
    if require_original:
        subprocess.run(["h5diff","-q",paths["managed"],paths["1"]],check=True)
    _,_,initial = read(checkpoint(root,finish-1),precise=True)
    peaks,limits,steps,weak,fluxes = [],[],[],[],{}
    for p in parts:
        folder = data/str(p)
        seq = list(records(folder/"sequence.csv"))
        assert len(seq)==p and all(int(r["goal"])==i for i,r in enumerate(seq,1))
        fluxes[p] = []
        response_rows = list(trace(folder,seq,initial,fluxes[p]))
        # Cross-check stage-file quadrature against the separate face ledger.
        seconds = fsum(float(r["dt_s"]) for r in seq)
        mean = [fsum(dt*((1-C2)*((a[i]+b[i])/2)+C2*c[i])
                     for dt,a,b,c in fluxes[p])/seconds for i in range(0,len(initial["F"]),NG)]
        assert (mean,fluxes[p][-1][-1][::NG])==flux[p]
        assert len(response_rows)==2*p*len(initial["T"])
        peaks.extend(r for r in response_rows if r["ledger_peak"])
        limits.extend(dict(parts=p,**r) for r in extrema(response_rows))
        for row in seq:
            group = [r for r in response_rows if r["step"]==int(row["step"])]
            weak.append(min(group,key=lambda r:r["min_energy_ratio"]))
            steps.append(dict(parts=p,step=row["step"],dt_s=row["dt_s"],err_est=row["err_est"],
                gas=max(r["gas"] for r in group),gas_after=max(r["gas_after"] for r in group),
                energy_fraction=max(r["energy_fraction"] for r in group),
                min_energy_ratio=min(r["min_energy_ratio"] for r in group),
                masked=sum(r["masked"] for r in group),
                ledger_fraction=group[0]["ledger_fraction"]))
    save(out/"response.csv",peaks)
    save(out/"positivity.csv",weak)
    save(out/"limits.csv",limits)
    save(out/"steps.csv",steps)
    locations = {(r["k"],r["ledger_group"]) for r in peaks}
    save(out/"coupled.csv",physical_peaks(initial,paths,parts,fluxes,locations))
    return paths,flux


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected TRIAL REPLAYS NEW_OUTPUT FINISH with assertions enabled")
    analyze(*map(Path,sys.argv[1:4]),int(sys.argv[4]))
