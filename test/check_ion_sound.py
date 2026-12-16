"""Check pure-H errors, equilibrium response and core shell derivatives."""
import csv
import gzip
import itertools
import math
from pathlib import Path
import sys

from scvh_core import CELL, EPS, numeric, save
from check_mixed_lw import rows
from check_scvh_pimc import BOHR, EV, M_H

KB=1.380649e-16
MODELS=[("omitted","false"),*itertools.product(("original","oscillator","bound_min","bound_max"),("false","true"))]
PHASES=("temperature","energy","low","high")
KEY=("rs","T0","step","k","phase","case","dissolve")


def pure(ref,path):
    records=iter(rows(path))
    for raw in rows(ref):
        r=numeric(raw)
        T,rs=r["T"],r["rs"]
        density=3*M_H/(4*math.pi*(rs*BOHR)**3)
        for model,penalty in MODELS:
            group={}
            for phase in PHASES:
                y=next(records)
                assert (y["phase"],y["case"],y["dissolve"])==(phase,model,penalty)
                a=group[phase]=numeric(y,("phase","case","dissolve"))
                assert (a["rs"],a["T"])==(rs,T)
                assert a["he"]==a["hep"]==a["hepp"]==0
                assert min(a[q] for q in ("h","hp","m","hm","mp","e"))>=0
                assert abs(a["e"]+a["hm"]-a["hp"]-a["mp"])<=8*EPS
                assert abs(a["h"]+a["hp"]+a["hm"]+2*(a["mp"]+a["m"])-1)<=8*EPS
                assert min(a[q] for q in ("P","Tfit","cv"))>0 and a["err"]<=1e-11
                assert abs(a["pressure_error"])<=128*EPS
                if phase=="temperature":
                    assert a["Tfit"]==T
                else:
                    e=r["E"]+dict(low=-1,energy=0,high=1)[phase]*r["sE"]
                    # Thermal normalization of the IE log-T equation.
                    assert abs(a["E"]-e)*EV<=2e-11*KB*a["Tfit"]
                    assert abs(a["energy_error"])<=2e-11
                pscale=a["P"]*1e10*M_H/(density*KB*a["Tfit"])
                gamma=a["chi_rho"]+pscale*a["chi_T"]**2/a["cv"]
                assert abs(a["gamma"]-gamma)<=256*EPS*max(1,abs(a["chi_rho"]),abs(gamma))
            t,u,lo,hi=group.values()
            assert lo["Tfit"]<u["Tfit"]<hi["Tfit"]
            # P can decrease on heating. Keep the signed response of
            # each endpoint and avoid assuming monotonicity.
            yield dict(rs=rs,T=T,case=model,dissolve=penalty,rho=density,
                       de=t["E"]-r["E"],dp=t["P"]/r["P"]-1,
                       fixed_dp=u["P"]/r["P"]-1,delta_T=u["Tfit"]/T-1,
                       minus_dp=lo["P"]/r["P"]-1,plus_dp=hi["P"]/r["P"]-1,
                       pressure_error=r["sP"]/r["P"],H2p=2*u["mp"],Hm=u["hm"],
                       **{phase+"_"+field:a[field] for phase,a in group.items()
                          for field in ("chi_rho","gamma")})
    assert next(records,None) is None


def check_core(states):
    reference={}
    for name,penalty in (("spin","false"),("dissolution","true")):
        with gzip.open(CELL/name/"equilibrium.csv.gz","rt") as f:
            for r in csv.DictReader(f):
                if r["helium"]=="true" and (r["case"],penalty) in MODELS:
                    reference[r["step"],r["k"],r["case"],penalty]=r
    assert len(reference)==182*len(MODELS)
    for key,y in states.items():
        if y["phase"]!="core":
            continue
        a=reference.pop((y["step"],y["k"],y["case"],y["dissolve"]))
        for old,new in (("p","P"),("u","u"),("T","T"),("cv","cv"),("hm","Hm")):
            assert a[old]==y[new]
        assert 2*float(a["mp"])==float(y["H2p"])
        assert min(float(y[q]) for q in ("cv","gamma","chi_rho"))>0
    assert not reference


def differences(states,path):
    seen=set()
    for row in rows(path):
        label=tuple(row[k] for k in KEY)
        source=states[label]
        h=float(row["h"])
        assert (label,h) not in seen
        seen.add((label,h))
        assert h in (1e-4,5e-5,2.5e-5)
        errors={}
        for k in ("cv","chi_T","chi_rho","gamma"):
            a,b=float(source[k]),float(row[k+"_fd"])
            assert math.isfinite(a) and math.isfinite(b) and a*b>0
            errors[k]=abs(a-b)/max(abs(a),1.)
        yield dict(zip(KEY,label,strict=True),h=h,**errors,maxwell=abs(float(row["maxwell"])))
    assert len(seen)==144*3 and len({label for label,_ in seen})==144


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected REFERENCE PURE SOUND NEW_OUT")
    ref,ions,sound,out=map(Path,sys.argv[1:])
    residuals=list(pure(ref,ions))
    assert len(residuals)==44*len(MODELS)
    states={tuple(r[k] for k in KEY):r for r in rows(sound/"states.csv")}
    assert len(states)==1746
    check_core(states)
    errors=list(differences(states,sound/"differences.csv"))
    out.mkdir()
    save(out/"comparison.csv",residuals)
    save(out/"errors.csv",errors)
