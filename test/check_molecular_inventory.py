"""Check nuclear, charge and reaction balances independently in the kinetic replay."""
from pathlib import Path
import math
import sys

from check_scatter_window import rows, save


def indexed(path,*keys):
    out={}
    for r in rows(path):
        key=tuple(r[k] for k in keys)
        assert key not in out
        out[key]=r
    return out


def audit(ions,study,fluxes):
    ref=indexed(ions/"tables/species.csv","step","k")
    solved=indexed(study/"results.csv","step","k","mode")
    failed=indexed(study/"failures.csv","step","k","mode")
    flux=indexed(fluxes,"step","k")
    expected={(str(n),str(k)) for n in range(235,293) for k in range(1,101)}
    assert ref.keys()==expected==flux.keys()
    assert not (solved.keys() & failed.keys())
    assert solved.keys() | failed.keys()=={(*key,mode) for key in expected for mode in ("coupled","fixed")}
    assert all(mode=="fixed" and float(r["error"])>64*math.ulp(1.)
               for (_,_,mode),r in failed.items())
    # 64 ulps is the nonlinear backward-error target. Allow a separate
    # 64 ulps for reconstructing budgets from rounded CSV densities.
    tol=128*math.ulp(1.)
    for step in range(235,293):
        counts=0
        peaks={key:0. for key in ("H","charge","minus","plus","h2","hp","electron")}
        iterations=0
        for i in range(1,101):
            key=str(step),str(i)
            a={k:float(x) for k,x in ref[key].items()}
            f={k:float(x) for k,x in flux[key].items()}
            assert all(math.isfinite(x) for x in f.values())
            for term in ("minus","plus","h2","hp","electron"):
                assert 0<=f[term]<=tol
                peaks[term]=max(peaks[term],f[term])
            for mode in ("fixed","coupled"):
                entry=(*key,mode)
                if entry in failed:
                    counts+=1
                    continue
                v={k:float(x) for k,x in solved[entry].items() if k!="mode"}
                assert all(math.isfinite(x) for x in v.values())
                assert 0<=v["err"]<=64*math.ulp(1.)
                for native,old in (("nH_tot","nH_tot"),("T","T"),("nH","h0"),("ne","e0"),
                                   ("nH2","m0"),("nHm","hm0"),("nH2p","mp0")):
                    assert a[native]==v[old]
                h,e,m,hm,mp=(v[name] for name in ("h","e","m","hm","mp"))
                assert min(h,e,m,hm,mp)>0
                hydrogen=math.fsum((h,a["nHp"],2*m,hm,2*mp,a["nHD"],-a["nH_tot"]))
                charge=math.fsum((e,hm,-mp,-a["nHp"],-a["nHep"],-2*a["nHepp"],-a["nDp"]))
                peaks["H"]=max(peaks["H"],abs(hydrogen)/a["nH_tot"])
                peaks["charge"]=max(peaks["charge"],abs(charge)/a["ne"])
                if mode=="fixed":
                    assert m==a["nH2"]
                else:
                    iterations=max(iterations,int(v["iter"]))
                    if i==1:
                        n=a["nH_tot"]
                        centre=dict(T=a["T"],initial_m=2*a["nH2"]/n,trace_mp=2*a["nH2p"]/n,
                                    m=2*m/n,mp=2*mp/n,hm=hm/n,e_ratio=e/a["ne"],
                                    proton=f["reduced"],turnovers=f["turnovers"])
        assert max(peaks.values())<=tol
        yield dict(step=step,fixed_failures=counts,iterations=iterations,**centre,**peaks)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected IONS STUDY FLUX NEW_CSV")
    save(Path(sys.argv[4]),list(audit(*map(Path,sys.argv[1:4]))))
