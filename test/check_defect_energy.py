"""Audit changes in stored energy between two solvers at one physical clock."""
from fractions import Fraction
from itertools import groupby
from math import fsum, isfinite, ulp
from pathlib import Path
import sys

from cloud_ledger_balance import rows
from cloud_prefix import clock_after, pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, shell_volume
from compare_projection_window import save, records, reference_window, summary
from check_growth_window import trajectory
from check_precision_storage import samples
from check_thermal_grid import profiles
from refinement_cost import stamp


def radiation(s):
    """Sum exactly over the binary64 volumes using both words of every band."""
    n=len(s["T"])
    check(len(s["E"])==len(s["radiation_lo"])==6*n,"Expected six compensated groups")
    def cell(i):
        volume=Fraction(shell_volume(s["r"][i],s["r"][i+1]))
        return volume*sum(Fraction(s["E"][j])+Fraction(s["radiation_lo"][j])
                          for j in range(6*i,6*i+6))
    return sum(map(cell,range(n)))


def changes(data,energy,finish):
    blocks=groupby(rows(energy/"shell.csv"),lambda r:r["parts"])
    for p,component,(parts,block) in zip((1,2,4),rows(energy/"components.csv"),blocks,strict=True):
        check(p==parts==component["parts"],"Different subdivisions")
        values=list(block)
        ledgers=[]
        states=[]
        times=[]
        for name in ("original","candidate"):
            path=data/name/str(p)
            steps=list(rows(path/"sequence.csv"))
            check(len(steps)==p and steps[-1]["step"]==finish+p-1,"Unexpected endpoint")
            _,t,s=read(path/f"trial-{finish+p-1}.h5",precise=True)
            states.append(s)
            times.append(t)
            ledgers.append(steps)
        a,b=states
        check(times[0]==times[1] and a["r"]==b["r"],"Clock or grid mismatch")
        check(len(values)==len(a["T"]),"Missing shells")
        for i,r in enumerate(values):
            check(i+1==r["k"] and r["r"]==a["r"][i+1] and r["T"]==a["T"][i] and
                  r["dT"]==b["T"][i]-a["T"][i] and r["spacing_T"]==ulp(r["T"]),
                  "Temperature or shell mismatch")
            dm=(Fraction(a["rho"][i])+Fraction(a["rho_lo"][i]))*Fraction(shell_volume(*a["r"][i:i+2]))
            check(float(dm)==r["mass"] and all(isfinite(v) for v in r.values()),"Invalid shell")
        def difference(key):
            return fsum(sign*r[key] for sign,series in zip((-1,1),ledgers) for r in series)
        def total(key):
            return fsum(r[key] for r in values)
        # Compare the telescoped step reports to the double-word
        # endpoint calculation without assuming a nonzero shift.
        cumulative=difference("dE_tot")
        signed=difference("imbalance")
        rad_a,rad_b=map(radiation,states)
        rad=float(rad_b-rad_a)
        shift=component["shift"]
        check(abs(fsum(r["gas"] for r in values)-component["gas"])<=
              fsum(ulp(r["gas"]) for r in values)+ulp(component["gas"]),"Incorrect gas sum")
        # Keep absolute differences for terms affected by cloud-wide
        # cancellation. No relative tolerance at a zero crossing.
        terms=(cumulative,difference("flux_work"),-difference("src_net"))
        observed=fsum(terms)
        # The first addition in each report subtracts nearby quantities
        # exactly. Charge one ulp for each remaining rounded sum.
        check(all(.5 <= -r["dE_tot"]/r["flux_work"] <= 2 for series in ledgers for r in series),
              "Expected nearly cancelling boundary work")
        check(abs(observed-signed)<=fsum(map(ulp,terms))+ulp(observed)+ulp(signed)+
              fsum(ulp(r["imbalance"]) for series in ledgers for r in series),"Changed signed ledger")
        largest=max(values,key=lambda r:abs(r["gas"]))
        yield dict(parts=p,imbalance=signed,stored=cumulative,component_shift=shift,
                   storage_gap=cumulative-shift,gas=component["gas"],
                   gas_gap=component["E_int"]-component["gas"],gross=fsum(abs(r["gas"]) for r in values),
                   kinetic=component["E_kin"],turbulence=component["E_turb"],gravity=component["E_grav"],
                   radiation=rad,radiation_gap=component["E_rad"]-rad,flux=difference("flux_work"),
                   source=difference("src_net"),temperature=total("from_T"),forward=total("forward"),
                   backward=total("backward"),shell=largest["k"] if largest["gas"] else None,maximum=largest["gas"],
                   outer_pair=fsum(r["gas"] for r in values[-2:]))


def audit(root,data,energy,out,finish):
    pin=root/"pin"
    start=finish-1
    pinned_provenance(root,pin/"prefix.sha256",[start,finish])
    previous,last=records(pin/"diagnostics.csv")
    t=stamp(previous,"time")
    ref=reference_window(pin,start,finish,slice_clock=t)
    check(stamp(last,"time")==stamp(ref[0],"time"),"Changed endpoint")
    dt=float(ref[0]["dt_s"])
    shifts=list(changes(data,energy,finish))
    series=[]
    totals=[]
    fields=[]
    for shift in shifts:
        p=shift["parts"]
        goals=[clock_after(t,dt*i/p) for i in range(1,p+1)]
        ends={}
        gaps={}
        for name in ("original","candidate","factored","restored"):
            if p==2 and name in ("factored","restored"):
                continue
            folder=data/name/str(p)
            steps,path=trajectory(root,folder,start,previous,ref,targets=goals)
            check(len(steps)==p and all(stamp(s,"time")==g for s,g in zip(steps,goals,strict=True)),
                  "Unmatched partition")
            ends[name]=path
            checked=list(samples(root,folder,energy/"storage"/str(p),steps,start=start,name=name))
            series.extend(dict(parts=p,**r) for r in checked)
            costs=summary(name,steps)
            sums={key:fsum(s[key] for s in checked) for key in
                  ("mass_gap_g","original","wide","isotope","residual","native_gap","shifted_gap")}
            gaps[name]=sums
            totals.append(dict(parts=p,**costs,**sums,
                abs_wide=fsum(abs(s["wide"]) for s in checked),
                max_dY=max(s["peak_dY"] for s in checked),
                max_dX=max(s["peak_dX"] for s in checked),
                max_error=max(float(s["err_est"]) for s in steps)))
        for key in ("native_gap","shifted_gap"):
            shift[key]=gaps["candidate"][key]-gaps["original"][key]
        shift["gas_wide"]=shift["gas"]+shift["native_gap"]
        for name in ("factored","restored"):
            if name in ends:
                fields.extend(dict(parts=p,solver=name,**r) for r in profiles(ends["candidate"],ends[name]))
    out.mkdir()
    save(out/"ledger.csv",shifts)
    save(out/"balances.csv",totals)
    save(out/"steps.csv",series)
    save(out/"profiles.csv",fields)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("This audit requires assertions")
    audit(*map(Path,sys.argv[1:5]),int(sys.argv[5]))
