"""Recover ion pressures from archived trace coefficients and audit force differences."""
import math
from pathlib import Path
import sys

from check_finite_ions import EPS, KB, hot, indexed, light, numeric, save
from check_ion_equilibrium import verify
from check_ion_spin import KEY


def cells(root, spin, stage):
    old=indexed(spin/"analytic/results.csv",*KEY)
    terms=indexed(spin/"analytic-terms.csv",*KEY,"species")
    data=indexed(stage/"finite/results.csv",*KEY)
    repeat=indexed(stage/"finite/repeat.csv",*KEY)
    eq=indexed(stage/"equilibrium.csv",*KEY,"helium")
    targets=indexed(root/"ions/equilibrium/targets.csv","step","k")
    assert old.keys()==data.keys()==repeat.keys() and len(data)==728
    assert not (stage/"finite/failures.csv").exists()
    for key,row in data.items():
        a=numeric(row,("case",))
        b=numeric(old[key],("case",))
        n,k,case=key
        N=float(targets[n,k]["nH_tot"])
        u=numeric(eq[*key,"true"],("case","helium"))
        assert a["T0"]==b["T0"]==u["T0"] and a["u0"]==b["u0"]==u["u0"]
        difference=float(repeat[key]["difference"])
        assert 0<=difference<=1e-10
        # The old trace exponent was computed without D or HD. Infer
        # the volumes from that table at a different thermodynamic state.
        def perturbers(r):
            return math.fsum(r[field] for field in ("e","h","m","nHe","nHep"))
        vh,vm=(-float(terms[*key,t]["penalty"])/perturbers(b) for t in ("Hm","H2p"))
        nc=perturbers(a)+a["nD"]+a["nHD"]
        scale=KB*a["T"]*nc
        ph,pm=scale*vh*a["hm"],scale*vm*a["mp"]
        assert min(ph,pm)>0 and abs((ph+pm)/a["direct"]-1)<=16*EPS
        yield dict(step=n,k=k,case=case,T=a["T"],Hm=a["hm"]/N,H2p=2*a["mp"]/N,
                   ln_weight_Hm=-nc*vh,ln_weight_H2p=-nc*vm,
                   reciprocal=a["hm"]*vh+a["mp"]*vm,ph=ph,pm=pm,
                   previous=b["pressure"],adjusted=a["pressure"]-a["direct"],
                   pressure=a["pressure"],repeat=difference,affinity=a["delta"],
                   eq_T=a["T"]/u["T"]-1,eq_p=a["pressure"]/u["p"]-1)


def forces(root, rows, new, prev):
    faces=indexed(root/"support/faces.csv","step","face")
    states={(r["step"],r["k"],r["case"]):r for r in rows}
    for f,b in zip(new,prev,strict=True):
        n,k,case=f["step"],f["face"],f["case"]
        assert (n,k,case)==(b["step"],b["face"],b["case"])
        x,y=(states[n,str(i),case] for i in (k,k+1))
        m=numeric(faces[n,str(k)])
        def impulse(field):
            return 4*math.pi*m["radius_cm"]**2*(x[field]-y[field])/m["dual_g"]
        rearranged=impulse("adjusted")-impulse("previous")
        h,p=impulse("ph"),impulse("pm")
        # Pressure differences involve two large, rounded shell pressures.
        scale=4*math.pi*m["radius_cm"]**2*(x["pressure"]+y["pressure"])/m["dual_g"]
        assert abs(math.fsum([b["response"],rearranged,h,p,-f["response"]]))<=32*EPS*scale
        yield dict(**f,Hm=x["Hm"],previous=b["response"],rearranged=rearranged,
                   direct_Hm=h,direct_H2p=p)


def audit(root,tables,spin,stage,out):
    eq=list(verify(root,root/"ions/equilibrium/targets.csv",stage/"equilibrium.csv",tables))
    rows=list(cells(root,spin,stage))
    new=hot(root,tables,stage/"finite",common=True)
    prev=hot(root,tables,spin/"analytic",common=True)
    ledgers=list(forces(root,rows,new,prev))
    assert len(ledgers)==672 and len(eq)==1680
    pulse=list(light(root,stage/"dissolution-pulse"))
    for a,b in zip(pulse,light(root,spin/"shared-pulse"),strict=True):
        assert (a["mode"],a["N"])==(b["mode"],b["N"])
        a["delta_H2"]=a["H2"]-b["H2"]
    out.mkdir()
    save(out/"cells.csv",rows)
    save(out/"forces.csv",ledgers)
    save(out/"pulse.csv",pulse)
    for name in ("repeat","affinity","eq_T","eq_p"):
        print(name,max(abs(r[name]) for r in rows))
    print("delta_H2",max(abs(r["delta_H2"]) for r in pulse))
    for name in ("bound_min","bound_max"):
        centre=[r for r in ledgers if r["case"]==name and r["face"]==1]
        print(name,sum(r["response"]>0 for r in centre),"outward of",len(centre))
        print(centre[-1])


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=6:
        raise SystemExit("Expected EARLY292 TABLES SPIN STAGE NEW_DIRECTORY")
    audit(*map(Path,sys.argv[1:]))
