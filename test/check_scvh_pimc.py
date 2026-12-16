"""Compare pure hydrogen EOS predictions to the Monte Carlo states."""
import math
from pathlib import Path
import sys

from check_mixed_lw import rows
from scvh_core import M_H, TABLES, EPS, numeric, pressure, table, save
from scvh_energy import OFFSET, mixture, invert

EV=1.602176634e-12
BOHR=5.29177210903e-9


def compare(tab,file,reference):
    tables={i:[table(tab/name,i) for name in TABLES] for i in (4,6)}
    for model,raw in zip(rows(file),rows(reference),strict=True):
        r=numeric(raw)
        y=numeric(model)
        rs,T=r["rs"],r["T"]
        assert (rs,T)==(y["rs"],y["T"])
        rho=3*M_H/(4*math.pi*(BOHR*rs)**3)
        assert math.isclose(rho,y["rho"],rel_tol=8*EPS)
        def error(p,e):
            return p/1e10/r["P"]-1,(e-OFFSET)*M_H/EV-r["E"]
        dp,de=error(y["pressure"],y["energy"])
        assert y["energy_error"]<1e-8
        result=dict(rs=rs,T=T,rho=rho,titan_dp=dp,titan_de=de)
        def fixed(method,temp,pl,p,ph):
            assert pl<p<ph and 0<r["sP"]<r["P"]
            result[method+"_du_T"]=temp/T-1
            result[method+"_du_P"]=p/1e10/r["P"]-1
            # Opposite endpoints of the quoted uncertainties, with
            # no statistical assumption about their covariance.
            result[method+"_low"]=pl/1e10/(r["P"]+r["sP"])-1
            result[method+"_high"]=ph/1e10/(r["P"]-r["sP"])-1
        fixed("titan",y["fixed_T"],y["p_low"],y["fixed_P"],y["p_high"])
        for method,size in (("linear",2),("cubic",4)):
            # Broad bracket about the ideal monatomic pressure.
            seed=rho/M_H*1.380649e-16*T
            p=pressure(tables[4],1.,T,rho,seed,size)
            t,x=math.log10(T),math.log10(p)
            v,_,_=mixture(tables[4],1.,t,x,size,-1)
            assert abs(v+math.log10(rho))<=128*EPS
            e,_,_=mixture(tables[6],1.,t,x,size,1)
            result[method+"_dp"],result[method+"_de"]=error(p,10**e)
            lo,fit,hi=(invert(tables,1.,t,x,rho,(r["E"]+s*r["sE"])*EV/M_H,size)
                       for s in (-1,0,1))
            fixed(method,fit[0],lo[1],fit[1],hi[1])
        for method in ("titan","linear","cubic"):
            result[method+"_sigma_p"]=result[method+"_dp"]*r["P"]/r["sP"]
            result[method+"_sigma_e"]=result[method+"_de"]/r["sE"]
        yield result


def changes(data,reference):
    # Differences along isotherms and isochores cancel any common
    # choice of energy zero. Keep the full endpoint error envelope.
    errors={(float(r["rs"]),float(r["T"])):float(r["sE"]) for r in rows(reference)}
    for held,varied in (("rs","T"),("T","rs")):
        for value in sorted({r[held] for r in data}):
            group=sorted((r for r in data if r[held]==value),key=lambda r:r[varied],
                         reverse=varied=="rs")
            for a,b in zip(group,group[1:]):
                yield dict(rs0=a["rs"],T0=a["T"],rs1=b["rs"],T1=b["T"],
                           envelope=sum(errors[r["rs"],r["T"]] for r in (a,b)),
                           **{m:b[m+"_de"]-a[m+"_de"] for m in ("titan","linear","cubic")})


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected SCVH95 NATIVE REFERENCE OUTPUT_DIR")
    data=list(compare(*map(Path,sys.argv[1:4])))
    assert len(data)==44
    out=Path(sys.argv[4])
    delta=list(changes(data,Path(sys.argv[3])))
    assert len(delta)==(44-6)+(44-8)
    save(out/"pimc.csv",data)
    save(out/"changes.csv",delta)
