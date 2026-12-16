"""Independent inventory, excitation energy and pressure checks at fixed gas energy."""
from pathlib import Path
import math
import sys

from check_scatter_window import rows, save
from check_hot_ions import bounds, weight
from cloud_dissociation import KB, partition

CASES=("omitted","original","oscillator","bound_min","bound_max")


def excitation(t,case,levels):
    # E_int/(kT) from the energy moment, independent of the derivative
    # of the log partition used in the Julia energy calculation.
    if case in ("omitted","original"):
        return 1.
    if case=="oscillator":
        terms=[(43*j*(j+1)/t,weight(j)) for j in range(61)]
        z=math.fsum(g*math.exp(-u) for u,g in terms)
        return math.fsum(u*g*math.exp(-u) for u,g in terms)/z+(3305/t)/math.expm1(3305/t)
    data=levels[case]
    z=partition(t,data)
    return math.fsum(g*math.exp(-e/(KB*t))*e for e,g in data)/(KB*t*z)


def indexed(path,keys):
    data=rows(path)
    table={tuple(r[k] for k in keys):r for r in data}
    assert data and len(table)==len(data)
    return table


def verify(parent,targets,results,tables):
    sources={r["step"]:r["checkpoint"] for r in rows(parent/"support/sources.csv")}
    faces=indexed(parent/"support/faces.csv",("step","face"))
    native=indexed(parent/"ions/tables/species.csv",("step","k"))
    baseline=indexed(targets,("step","k"))
    candidates=indexed(results,("step","k","case","helium"))
    lo,hi=bounds(tables)
    levels=dict(bound_min=lo,bound_max=hi)
    assert list(sources)==list(map(str,range(279,293)))
    assert len(baseline)==100*len(sources)
    assert len(candidates)==13*len(CASES)*2*len(sources)
    for n,checkpoint in sources.items():
        for k in range(1,101):
            r=baseline[n,str(k)]
            assert r["checkpoint"]==checkpoint
            b=native[n,str(k)]
            for key in ("T","rho","nH_tot","nH","nH2","nHp","nHe","nHep","nHepp","ne","nHD","nDp"):
                assert float(r[key])==float(b[key])
            m=faces[n,str(k if k<100 else 99)]
            assert float(r["p"])==float(m["p" if k<100 else "p_right"])
        for case in CASES:
            for helium in ("false","true"):
                profile=[]
                for k in range(1,14):
                    base=baseline[n,str(k)]
                    row=candidates[n,str(k),case,helium]
                    b={key:float(x) for key,x in base.items() if key!="checkpoint"}
                    q={key:float(x) for key,x in row.items() if key not in ("case","helium")}
                    assert all(math.isfinite(x) for x in q.values())
                    assert (q["T0"],q["p0"],q["u0"])==(b["T"],b["p"],b["u"])
                    assert min(q[x] for x in ("T","p","cv","h","hp","m","he","hep","hepp","e"))>0
                    assert (q["hm"]==q["mp"]==0 if case=="omitted" else min(q["hm"],q["mp"])>0)
                    total=b["nH_tot"]
                    hydrogen=math.fsum((q["h"],q["hp"],2*q["m"],q["hm"],2*q["mp"],b["nHD"]/total))
                    he=math.fsum(b[x] for x in ("nHe","nHep","nHepp"))/total
                    charge=math.fsum((q["hp"],q["mp"],-q["hm"],q["hep"],2*q["hepp"],b["nDp"]/total))
                    # Linear identities use at most eight operations.
                    assert abs(hydrogen-1.)<=8*math.ulp(1.)
                    assert abs(q["he"]+q["hep"]+q["hepp"]-he)<=8*math.ulp(he)
                    assert abs(q["e"]-charge)<=8*math.ulp(charge+q["hm"])
                    if helium=="false":
                        assert q["hep"]==b["nHep"]/total and q["hepp"]==b["nHepp"]/total
                    assert q["gradient"]<=1e-11
                    assert abs(q["pressure_error"])<=1e-11
                    assert abs(q["energy_error"])<=2e-11
                    assert abs(q["u"]-b["u"])*b["rho"]/(total*KB*q["T"])<=2e-11
                    # Moment and differentiated partition use independent
                    # summation orders over up to 423 levels.
                    assert abs(excitation(q["T"],case,levels)-1-q["extra"])<=512*math.ulp(1.)
                    profile.append(q)
                for k,(a,b) in enumerate(zip(profile,profile[1:]),1):
                    f={key:float(x) for key,x in faces[n,str(k)].items()}
                    area=4*math.pi*f["radius_cm"]*f["radius_cm"]
                    def term(p,r):
                        return area*((p+f["pt"])-(r+f["pt_right"]))/f["dual_g"]
                    assert term(a["p0"],b["p0"])==f["pressure"]
                    corrected=term(a["p"],b["p"])
                    yield dict(step=n,face=k,case=case,helium=helium,
                               original=f["pressure"]/(-f["gravity"]),
                               ratio=corrected/(-f["gravity"]),du_dt=f["du_dt"],
                               fixed_other_terms=f["du_dt"]+(corrected-f["pressure"]))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=6:
        raise SystemExit("Expected PARENT TARGETS RESULTS TABLES NEW_CSV")
    save(Path(sys.argv[5]),list(verify(*map(Path,sys.argv[1:5]))))
