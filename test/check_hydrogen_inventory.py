"""Independent budget and paired differences in fixed-temperature hydrogen probes."""
import math
from pathlib import Path
import sys

from check_molecular_inventory import indexed, save


def compare(native,experiment,steps=range(235,293)):
    original=indexed(native,"step","k")
    rows=indexed(experiment,"step","k","use")
    expected={(str(n),str(k)) for n in steps for k in range(1,101)}
    assert original.keys()==expected
    assert rows.keys()=={(*key,x) for key in expected for x in ("false","true")}
    for n in steps:
        h_error=e_error=rate_error=0.
        pairs=[]
        for k in range(1,101):
            key=str(n),str(k)
            d={i:float(v) for i,v in original[key].items()}
            solutions=[]
            for choice in ("false","true"):
                r={i:float(v) for i,v in rows[(*key,choice)].items() if i!="use"}
                assert all(math.isfinite(v) for v in r.values())
                for prior,current in (("nH","h0"),("ne","e0"),("nH2","m0"),("nHp","p0"),
                                      ("T","T"),("nH_tot","nH_tot")):
                    assert d[prior]==r[current]
                h,e,m,p,a,b=(r[i] for i in ("h","e","m","p","hm","mp"))
                assert min(h,e,m,p,a,b,r["proton_scale"],r["dt"])>0
                assert 0<=r["err"]<=64*math.ulp(1.)
                hydrogen=math.fsum((h,p,a,2*m,2*b,d["nHD"],-d["nH_tot"]))
                charge=math.fsum((e,a,-p,-b,-d["nHep"],-2*d["nHepp"],-d["nDp"]))
                added=r["molecular"] if choice=="true" else 0.
                rate=math.fsum(((p-d["nHp"])/r["dt"],-r["base"],-added))
                h_error=max(h_error,abs(hydrogen)/d["nH_tot"])
                e_error=max(e_error,abs(charge)/d["ne"])
                rate_error=max(rate_error,abs(rate)/r["proton_scale"])
                solutions.append(r)
            u,v=solutions
            assert u["dt"]==v["dt"]
            total=d["nH_tot"]
            pairs.append(dict(k=k,p=v["p"]/total,m=2*v["m"]/total,mp=2*v["mp"]/total,
                              dp=v["p"]/u["p"]-1,de=v["e"]/u["e"]-1,
                              dm=2*(v["m"]-u["m"])/total))
        assert max(h_error,e_error,rate_error)<=128*math.ulp(1.)
        result=dict(step=n,H=h_error,charge=e_error,proton=rate_error,**pairs[0])
        for name in ("dp","de","dm"):
            peak=max(pairs,key=lambda r:abs(r[name]))
            result[name+"_peak"]=peak[name]
            result[name+"_shell"]=peak["k"]
        yield result


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected ORIGINAL RESULTS NEW_CSV")
    save(Path(sys.argv[3]),list(compare(*map(Path,sys.argv[1:3]))))
