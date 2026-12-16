"""Check both HD exchange cycles, conserved inventories and the central force."""
from decimal import Decimal, localcontext
from itertools import product
import math
from pathlib import Path
import sys

from check_finite_ions import EPS, check_conservation, numeric
from check_ion_trbdf2 import indexed, rows, save
from check_hot_chemistry import initial_inventory
from check_ir_mixed_trial import mixed_contract
from check_scatter_window import clock, digest, snapshot
from cloud_chemistry import M_HE
from cloud_dissociation import KB, EV, D0

STEPS=range(292,304)
SHELLS=(1,2,13,14,15,16)
MODES=("native","keep_forward","keep_reverse")
LEVELS=(1,2,4)


def ratios(x,mode):
    # Independently evaluate the branches sampled here. The use of
    # fitted rates outside their validity range is tested, not endorsed.
    t=x["T"]
    assert 2000<t<2e5
    l=math.log10(t)
    k50=2e-10*t**.402*math.exp(-37.1/t)-3.31e-17*t**1.48
    k51=2.06e-10*t**.396*math.exp(-33/t)+2.03e-9*t**(-.332)
    k52=1e-9*(.417+.846*l-.137*l*l) if t<=1e4 else 1.609e-9
    k53=1.1e-9*math.exp(-488/t)
    k54=3.17e-10*math.exp(-5207/t)
    k55=5.25e-11*math.exp(-4430/t+173900/t**2)
    required=math.exp((4.51383*EV-D0)/(KB*t))
    expected=dict(k50=k50,k51=k51,association=required)
    if mode!="keep_reverse":
        expected.update(k52=k52,k54=k54)
    if mode!="keep_forward":
        expected.update(k53=k53,k55=k55)
    expected.update(neutral=x["k54"]/x["k55"],charged=x["k50"]*x["k52"]/(x["k51"]*x["k53"]))
    # Allow elementary-function rounding across libms. Check both
    # algebraic identities directly, independent of the chosen anchor.
    for k,v in expected.items():
        assert x[k]>0 and abs(x[k]-v)<=16*math.ulp(v),(k,x[k],v)
    if mode!="native":
        for k in ("neutral","charged"):
            assert abs(x[k]-required)<=8*math.ulp(required)


def flux(r,label,forward,backward):
    # A chain of two products on each side followed by subtraction.
    # Use the sum of the two gross rates as the rounding scale.
    with localcontext() as ctx:
        ctx.prec=60
        a,b=[math.prod(Decimal(r[k]) for k in keys) for keys in (forward,backward)]
        assert abs(Decimal(r[label])-(a-b))<=Decimal(4*EPS)*(a+b)
        return float(a+b)


def inputs(folder):
    _,contract=mixed_contract(200)
    faces=indexed(folder/"profiles/x1/faces.csv","step","face")
    archive=indexed(folder/"original/steps.csv","step")
    sources=indexed(folder/"profiles/x1/sources.csv","step")
    for n in STEPS:
        path=folder/f"original/checkpoint-{n}"
        assert digest(path/"stream.h5")==sources[str(n),]["checkpoint"]
        snap=snapshot(path,contract)
        step=archive[str(n),]
        assert clock(step)==(snap.time,snap.time_lo)
        for k in SHELLS:
            f=numeric(faces[str(n),str(k)])
            initial=initial_inventory(snap.state,k-1)
            initial["nD_tot"]=initial["d_over_h"]*initial["nH_tot"]
            initial["nHe_tot"]=initial["rho"]*initial["Y"]/M_HE
            initial.update(pressure=f["p"],dt=float(step["dt"]),nHm=0.,nH2p=0.)
            yield (n,k),(initial,f)


def verify(base,folder,mode):
    raw=iter(rows(folder/"initial.csv"))
    solved=iter(rows(folder/"stages.csv"))
    for (n,k),(initial,face) in base.items():
        old=numeric(next(raw))
        assert (old["step"],old["shell"])==(n,k)
        ratios(old,mode)
        assert all(initial[key]==v for key,v in old.items() if key in initial)
        d=math.fsum([old["nD"],old["nDp"],old["nHD"]])
        assert abs(d-initial["nD_tot"])<=4*math.ulp(initial["nD_tot"])
        for count in LEVELS:
            peak=err=worst=0.
            for i in range(1,count+1):
                s=next(solved)
                assert s["retried"] in ("false","true")
                r=numeric(s,("retried",))
                assert (r["step"],r["shell"],r["dt"],r["N"],r["i"])==(n,k,old["dt"],count,i)
                ratios(r,mode)
                check_conservation(r,initial)
                assert 0<=r["defect"]<=64*EPS and r["pressure"]>0
                peak=max(peak,r["defect"])
                err=max(err,abs(r["energy"]-old["energy"])*old["rho"]/(KB*old["T"]*initial["nH_tot"]))
                assert err<=64*EPS
                worst=max(worst,*(r[q] for q in ("minus","plus","h2","hp","electron")))
                assert worst<=128*EPS
                gross=flux(r,"fr",("k52","nDp","nH2"),("k53","nHD","nHp"))
                gross+=flux(r,"nx",("k54","nD","nH2"),("k55","nHD","nH"))
            yield dict(step=n,shell=k,mode=mode,parts=count,dt=r["dt"],
                       initial_T=old["T"],initial_pressure=old["pressure"],
                       T=r["T"],pressure=r["pressure"],h2=2*r["nH2"]/initial["nH_tot"],
                       hd=r["nHD"]/initial["nD_tot"],hp2=2*r["nH2p"]/initial["nH_tot"],
                       exchange=r["fr"]+r["nx"],gross=gross,
                       neutral_ratio=r["neutral"]/r["association"],
                       charged_ratio=r["charged"]/r["association"],
                       defect=peak,energy=err,flux=worst)
    assert next(raw,None) is None and next(solved,None) is None


def forces(base,grid):
    for n in STEPS:
        _,f=base[n,1]
        a=f["radius_cm"]
        area=4*math.pi*a*a
        for count,mode in product(LEVELS,MODES):
            left,right=[grid[n,k,count,mode] for k in (1,2)]
            def gradient(field):
                return area*((left[field]+f["pt"])-(right[field]+f["pt_right"]))/f["dual_g"]
            assert gradient("initial_pressure")==f["pressure"]
            g=gradient("pressure")
            yield dict(step=n,mode=mode,parts=count,original=f["du_dt"],pressure=g,
                       gravity=f["gravity"],rate=f["du_dt"]+(g-f["pressure"]))


def differences(grid):
    """Separate rate sensitivity at four parts from time subdivision effects."""
    for n,k,mode in product(STEPS,SHELLS,MODES):
        end=grid[n,k,4,mode]
        for comparison,reference in (("native",grid[n,k,4,"native"]),
                                     ("two_parts",grid[n,k,2,mode])):
            if mode=="native" and comparison=="native":
                continue
            delta={key:(end[key]-reference[key])/reference[key]
                   for key in ("pressure","h2","hd")}
            yield dict(step=n,shell=k,mode=mode,reference=comparison,
                       delta_K=end["T"]-reference["T"],**delta,
                       exchange_over_gross=end["exchange"]/end["gross"])


def audit(source,folder,out):
    base=dict(inputs(source))
    data=[x for mode in MODES for x in verify(base,folder/mode,mode)]
    grid={(r["step"],r["shell"],r["parts"],r["mode"]):r for r in data}
    assert len(grid)==len(data)
    out.mkdir()
    save(out/"states.csv",data)
    save(out/"differences.csv",list(differences(grid)))
    save(out/"forces.csv",list(forces(base,grid)))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected COUPLED CELL_TRIALS NEW_OUT")
    audit(*map(Path,sys.argv[1:]))
