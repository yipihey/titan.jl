"""Check the five-equation probe against the saved energy and face forces."""
from pathlib import Path
import math
import sys

from check_molecular_inventory import indexed, save
from check_ion_equilibrium import KB, excitation


def verify(parent,study):
    base=indexed(parent/"ions/equilibrium/targets.csv","step","k")
    forces=indexed(parent/"support/faces.csv","step","face")
    cases=indexed(study,"step","k","oscillator")
    expected={(str(n),str(i),o) for n in range(279,293) for i in range(1,14) for o in ("true","false")}
    assert cases.keys()==expected
    tol=128*math.ulp(1.)
    for step in map(str,range(279,293)):
        for mode in ("false","true"):
            state=[]
            for k in map(str,range(1,14)):
                b={i:float(v) for i,v in base[step,k].items() if i!="checkpoint"}
                r={i:float(v) for i,v in cases[step,k,mode].items() if i!="oscillator"}
                assert all(math.isfinite(x) for x in r.values()) and 0<=r["err"]<=tol/2
                assert (r["T0"],r["p0"],r["u0"])==(b["T"],b["p"],b["u"])
                h,e,m,p,a,c=(r[i] for i in ("h","e","m","p","hm","mp"))
                assert min(h,e,m,p,a,c,r["pressure"],r["T"])>0
                n=b["nH_tot"]
                hydrogen=math.fsum((h,p,a,2*m,2*c,b["nHD"],-n))/n
                charge=math.fsum((e,a,-p,-c,-b["nHep"],-2*b["nHepp"],-b["nDp"]))/b["ne"]
                energy=(r["energy"]-r["u0"])*b["rho"]/(n*KB*r["T0"])
                assert max(map(abs,(hydrogen,charge,energy)))<=tol
                case="oscillator" if mode=="true" else "original"
                assert abs(excitation(r["T"],case,None)-1-r["extra"])<=tol
                state.append((r,energy,2*m/n,2*c/n))
            for k,((left,energy,m,c),(right,*_)) in enumerate(zip(state,state[1:]),1):
                f={i:float(v) for i,v in forces[step,str(k)].items()}
                assert (f["p"],f["p_right"])==(left["p0"],right["p0"])
                def pressure(key):
                    area=4*math.pi*f["radius_cm"]*f["radius_cm"]
                    return area*((left[key]+f["pt"])-(right[key]+f["pt_right"]))/f["dual_g"]
                old,new=pressure("p0"),pressure("pressure")
                assert old==f["pressure"]
                yield dict(step=step,face=k,oscillator=mode,T=left["T"],h2=m,h2p=c,energy=energy,
                           ratio=new/(-f["gravity"]),original=f["du_dt"],response=f["du_dt"]+(new-old))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected PARENT STUDY NEW_CSV")
    save(Path(sys.argv[3]),list(verify(*map(Path,sys.argv[1:3]))))
