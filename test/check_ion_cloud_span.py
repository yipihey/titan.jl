"""Audit continuous chemical-clock restarts and LW transport of balance defects."""
from collections import Counter
import math
from pathlib import Path
import sys

from check_ion_chemical_clock import compare, verify_run
from check_ion_radhydro import C, EPS, KB, TOL, records, save

STOP=100000*365.25*86400
CAPS={"c10":.01,"c5":.005}


def stage(prefix,suffix,out):
    """Index two immutable segments. Never copy or repair a state at the join."""
    out.mkdir()
    n=0
    for src in (prefix,suffix):
        paths=set(src.iterdir())
        assert paths and all(p.is_dir() and not p.is_symlink() for p in paths)
        for i in range(n+1,n+len(paths)+1):
            step=src/f"step-{i}"
            assert step in paths and (step/"checkpoint/latest.toml").is_file(),step
            (out/step.name).symlink_to(step.resolve())
        n+=len(paths)
    return n


def advance(previous,coefficients):
    """One outward sweep on a fixed history. Energies in erg per cm³.

    Retain transport, absorption, storage and the swept-volume correction.
    Hold gas, emissivities, angular factors and mechanical powers fixed.
    Input perturbations are signed residual, unsigned relaxed-only residual
    and unsigned total residual. The signed case removes relaxed rows only.
    """
    incoming=(0.,)*3
    result=[]
    for past,(volume,old_volume,outflow,alpha,residual,relaxed) in zip(previous,coefficients,strict=True):
        assert min(volume,old_volume)>0 and min(outflow,alpha)>=0
        injected=residual if relaxed else 0.
        source=(-injected,abs(injected),abs(residual))
        diagonal=volume*(1+alpha)+outflow
        now=tuple(math.fsum((p*old_volume,q,s*volume))/diagonal
                  for p,q,s in zip(past,incoming,source,strict=True))
        assert all(map(math.isfinite,now)) and abs(now[0])<=now[1]<=now[2]
        incoming=tuple(outflow*x for x in now)
        result.append(now)
    return result


def first_face(s,old,new,mass):
    """Compare the pressure information available to the required acceleration."""
    a,b=old[0]["r"],new[0]["r"]
    area=4*math.pi/3*(a*a+a*b+b*b)
    factor=area/(.5*(mass[0]+mass[1]))
    p,q=[.5*(old[k]["pressure"]+new[k]["pressure"]) for k in (0,1)]
    spacing=max(math.ulp(p),math.ulp(q))*factor
    required=math.fsum([s["net_accel"],-s["gravity_accel"],-s["viscous_accel"],-s["radiation_accel"]])
    # Also difference the two pressures before averaging in time. This
    # avoids rounding away jumps smaller than one midpoint spacing.
    centered=.5*factor*math.fsum([state[0]["pressure"]-state[1]["pressure"] for state in (old,new)])
    return dict(radius=b,acc_pressure=s["pressure_accel"],acc_gravity=s["gravity_accel"],
                acc_visc=s["viscous_accel"],acc_radiation=s["radiation_accel"],acc_net=s["net_accel"],
                acc_required=required,acc_spacing=spacing,acc_centered=centered,
                gravity_spacings=-s["gravity_accel"]/spacing,
                mismatch=(s["pressure_accel"]-required)/abs(s["gravity_accel"]))


class Transport:
    def __init__(self,name):
        self.name=name
        self.steps=[]
        self.totals=[]
        self.previous=[]

    def __call__(self,path,s,old,new,mass,groups,rows,used):
        n=len(new)
        if not self.steps:
            self.previous=[(0.,)*3]*n
            self.totals=[Counter() for _ in new]
        dt=s["dt"]
        relaxed={r["k"] for r in used if r["iteration"]==s["passes"]}
        final=[x for x in records(path,"lw") if x["pass"]==s["passes"]]
        coeff=[]
        depths=[]
        for j,(a,b,m,x) in enumerate(zip(old,new,mass,final,strict=True),1):
            g=groups[j,3]
            assert x["k"]==j and x["E"]==g["E"] and x["T"]==b["T"]
            assert (abs(x["residual"])/x["scale"]>TOL)==(j in relaxed)
            terms=(x["E"],-x["E0"],g["absorption"],-g["emission"],-g["lines"],g["div"])
            assert abs(math.fsum(terms)-x["residual"])<=8*EPS*math.fsum(map(abs,terms))
            # The Run 63 first moment is exactly tied below tau=0.1.
            depths.append(b["rho"]*g["chi"]*(b["r"]-(new[j-2]["r"] if j>1 else 0.)))
            h=g["h"] if j<n else g["surface"]
            assert 0<=h<=1
            area=4*math.pi/3*(a["r"]**2+a["r"]*b["r"]+b["r"]**2)
            volume=m/b["rho"]
            coeff.append((volume,volume-m*b["dv"],dt*area*C*h,
                          g["absorption"]/g["E"],x["residual"],j in relaxed))
        tau=max((l+r)/2 for l,r in zip(depths,depths[1:]))
        assert tau<=.1
        self.previous=advance(self.previous,coeff)
        for values,t,x,row,c in zip(self.previous,self.totals,final,rows,coeff,strict=True):
            signed,guard,total=values
            ratio=guard/x["E"]
            t["signed"]+=row["forward"]*signed/x["E"]
            t["shielded"]+=row["forward"]*ratio
            t["unshielded"]+=x["dose"]*guard
            t["absorption"]+=guard*c[3]/x["thermal"]
            t["all"]+=x["dose"]*total
            t["peak"]=max(t["peak"],ratio)
        # Undo the thermal normalization for a signed whole-grid integral.
        thermal=math.fsum(m*b["H"]*KB*a["T"] for a,b,m in zip(old,new,mass,strict=True))
        self.steps.append(dict(run=self.name,step=s["step"],time=s["time"],tau=tau,
            passes=s["passes"],guard_passes=len({r["iteration"] for r in used}),
            relaxed=len(relaxed),signed_erg=s["whole"]*thermal,outer_erg=s["outer_boundary_erg"],
            surface_erg=s["surface_erg"],storage_erg=s["radiation_erg"],heat_erg=s["heat_erg"],
            lw_erg=s["lw_erg"],**first_face(s,old,new,mass)))

    def summary(self):
        return [dict(run=self.name,k=k,**v) for k,v in enumerate(self.totals,1)]


def check(parent,runs,out,names):
    tables={key:[] for key in ("summary","history","shells","sources","transport","balances")}
    profiles={}
    for name in names:
        audit=Transport(name)
        args=(parent/"parent/base",runs/name,name,0,CAPS[name],parent/"parent/ir8")
        result,history,shells,profile,sources=verify_run(*args,end=STOP,observe=audit)
        profiles[name]=profile
        tables["summary"].append(result)
        tables["history"].extend(history)
        tables["shells"].extend(shells)
        tables["sources"].extend(sources)
        tables["transport"].extend(audit.summary())
        tables["balances"].extend(audit.steps)
    if len(profiles)==2:
        tables["differences"]=compare(profiles,"c10","c5")
    out.mkdir()
    for name,rows in tables.items():
        save(out/f"{name}.csv",rows)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected PARENT RUNS OUTPUT with assertions enabled")
    check(*map(Path,sys.argv[1:]),CAPS)
