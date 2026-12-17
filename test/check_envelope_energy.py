"""Compare accepted thermal rows with the global ledger on Run 93's fine schedule."""
import argparse
import math
import tomllib
from fractions import Fraction
from pathlib import Path

from check_exchange_refinement import records, require, rows
from check_exchange_install import audit as verify_install, save
from cloud_binding import CHI_H, M_H
from central_h2_budget import GAMMA, B, C2
from compare_cloud_states import read


# Titan.Composition.SPECIES, from protons through free neutrons.
MASS_NUMBERS=(1,2,3,4,12,14,16,20,24,28,32,36,40,44,48,52,56,54,1)


def isotope_changes(initial,state,k):
    def increment(i):
        name=f"Y_nuc_{i}"
        return state[name][k]-initial[name][k]
    return math.fsum(a*increment(i) for i,a in enumerate(MASS_NUMBERS,1))


def passive_storage(rho0,rhog,rho1,volume,y):
    """Give one passive isotope the same abundance at all three times.

    Compare the legacy Float64 storage numerators against the exact
    mass change times y, in units of shell mass times one spacing of y.
    Treat even the binary64 BDF coefficient as an exact input.
    """
    mn,mg,m1=(r*volume for r in (rho0,rhog,rho1))
    ms=mg+B*(mg-mn)
    ys=(mg*y+B*(mg*y-mn*y))/ms
    n,g,end=(Fraction(r)*Fraction(volume) for r in (rho0,rhog,rho1))
    def defect(value,delta,m):
        return float((Fraction(value)-Fraction(y)*delta)/(m*Fraction(math.ulp(y))))
    return dict(tr=defect(mg*y-mn*y,g-n,g),
                bdf=defect(m1*y-ms*ys,end-g-Fraction(B)*(g-n),end),
                history=(ys-y)/math.ulp(y))


def shell_terms(t,rad,h):
    """Return signed energy terms in erg. The gas component may already include radiation."""
    power=t["temperature"]
    require(t["combined"] in (0,1) and len(rad)==6 and t["rho"]>0 and t["T"]>0
            and t["volume"]>0 and t["mass"]==t["rho"]*t["volume"] and t["cs"]>0
            and all(math.isfinite(x) for x in (*t.values(),*rad,h)) and h>0,"Bad stage row")
    total=power if t["combined"] else math.fsum((power,*rad))
    gas=math.fsum((power,*(-r for r in rad))) if t["combined"] else power
    return dict(thermal=h*total,gas=h*gas,rad=h*math.fsum(rad),
                mass_gap=h*t["mass_rate"],mass_energy=h*t["mass_rate"]*t["e"],
                internal_spacing=t["mass"]*math.ulp(t["e"]),
                density_spacing=t["volume"]*math.ulp(t["rho"])*abs(t["e"]))


def in_both_references(imbalance,mass_gap,offset,shifted):
    # e_fixed = e_original - offset. The residual changes by the
    # same offset times the unclosed mass including boundary flux.
    shift=mass_gap*offset
    return (imbalance+shift,imbalance) if shifted else (imbalance,imbalance-shift)


def audit(source,root,arm):
    cfg=tomllib.loads((source/"config.toml").read_text())
    bc=tomllib.loads((source/"boundary.toml").read_text())
    offset=-CHI_H*cfg["microphysics"]["x_primordial"]/M_H
    _,_,previous=read(source/"ck/ck_000000244.h5")
    initial=previous
    require(len(initial["Y_nuc"])==101*len(MASS_NUMBERS),"Unexpected nuclear inventory")
    require(bc["inner_kind"]=="wall" and bc["outer_kind"]=="inflow" and
            previous["u"][-1]==bc["u_outer"]<0 and previous["r"][0]==0,"Unexpected boundary")
    boundary=4*math.pi*previous["r"][-1]**2*bc["rho_outer"]*bc["u_outer"]
    trace=iter(rows(root/"thermal.csv"))
    power=iter(rows(root/"powers.csv"))
    events=records(root/"steps.csv")
    budgets=rows(root/"radiation_budget.csv")
    costs=rows(root/"conservation.csv")
    shells=[]
    summary=[]
    passive=[]
    for event,ledger,budget in zip(events,costs,budgets,strict=True):
        step=int(event["step"])
        dt=float(event["dt_s"])
        require(step==ledger["step"]==budget["step"] and dt==budget["dt_s"],"Budget mismatch")
        file=f"step-{step}.h5"
        _,clock,state=read(root/file,precise=True)
        require(state["r"]==previous["r"] and state["u"][-1]==bc["u_outer"],"Boundary drift")
        require(clock==(float(event["time_s"]),float(event["time_lo_s"])),"Checkpoint clock")
        grid=[]
        for k in range(1,102):
            groups=[next(power) for _ in range(6)]
            require(all((r["step"],r["shell"],r["group"])==(step,k,g)
                        for g,r in enumerate(groups,1)),"Bad group order")
            grid.append(groups)
        parts=[]
        changes=[]
        mid=[]
        for part,h,label in ((1,dt*GAMMA*(1+B),"tr_erg_s"),(2,dt*C2,"bdf_erg_s")):
            for k,groups in enumerate(grid,1):
                r=next(trace)
                require((r["step"],r["part"],r["k"])==(step,part,k),"Bad stage ordering")
                if part==1:
                    mid.append(r)
                if part==2:
                    require((r["rho"],r["T"])==(state["rho"][k-1],state["T"][k-1]),"Changed endpoint")
                    require(r["volume"]==mid[k-1]["volume"],"Grid moved")
                    changes.append((r["rho"]-previous["rho"][k-1])*r["volume"])
                    if arm=="direct":
                        passive.append(dict(step=step,k=k,**passive_storage(
                            previous["rho"][k-1],mid[k-1]["rho"],r["rho"],r["volume"],
                            initial["Y_nuc_1"][-1])))
                terms=shell_terms(r,[g[label] for g in groups],h)
                parts.append(dict(arm=arm,step=step,part=part,k=k,combined=int(r["combined"]),**terms))
        shells.extend(parts)
        def total(key,first=1):
            return math.fsum(x[key] for x in parts if x["k"]>=first)
        peak=max(parts,key=lambda x:abs(x["thermal"]))
        esc=ledger["h2_escaped_erg"]-ledger["h2_held_erg"]
        observed_gap=math.fsum([*changes,boundary*dt])
        base,fixed=in_both_references(ledger["imbalance"],observed_gap,offset,arm in ("fixed","both"))
        def spacings(i):
            key=f"Y_nuc_{i}"
            y=initial[key][-1]
            return (state[key][-1]-y)/math.ulp(y)
        drift=[isotope_changes(initial,state,k) for k in range(101)]
        summary.append(dict(arm=arm,step=step,dt=dt,imbalance=ledger["imbalance"],
            original_erg=base,fixed_erg=fixed,observed_gap=observed_gap,
            outer_p_ulp=spacings(1),outer_d_ulp=spacings(2),outer_he4_ulp=spacings(4),
            outer_dsum=drift[-1],max_dsum=max(map(abs,drift)),
            thermal=total("thermal"),gas=total("gas"),rad=total("rad"),line=esc,
            remainder=math.fsum((ledger["imbalance"],-total("thermal"),-esc)),
            outer=total("thermal",100),mass_energy=total("mass_energy"),
            outer_mass_energy=total("mass_energy",100),mass_gap=total("mass_gap"),
            peak=peak["thermal"],shell=peak["k"],part=peak["part"]))
        previous=state
    require(next(trace,None) is None and next(power,None) is None,"Trailing rows")
    return summary,shells,passive


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ("reference","trial","out"):
        parser.add_argument(k,type=Path)
    parser.add_argument("--trials",choices=("fixed","factored","both"),nargs="+",default=[])
    args=parser.parse_args()
    tables=[]
    spectra=[]
    differences=[]
    for m in ("aligned","direct",*args.trials):
        profiles=[] if m in args.trials else None
        stats,=verify_install(args.reference,args.trial/m,[8],profiles,
                              powers=True,baseline="aligned" if m=="aligned" else "direct")
        if profiles:
            differences.extend(dict(arm=m,**p) for p in profiles)
        spectra.append(dict(arm=m,**stats))
        tables.append(audit(args.reference/"input",args.trial/m/"bins-8",m))
    args.out.mkdir()
    for i,name in enumerate(("steps","shells")):
        save(args.out/(name+".csv"),[item for t in tables for item in t[i]])
    save(args.out/"spectra.csv",spectra)
    save(args.out/"passive.csv",tables[1][2])
    if differences:
        save(args.out/"differences.csv",differences)
