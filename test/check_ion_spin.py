"""Check the analytic Helmholtz response, ion weights and both illumination controls."""
import math
from pathlib import Path
import statistics
import sys

from check_finite_ions import EPS, hot, indexed, light, numeric, save

KEY = ("step","k","case")
FIELDS = "T pressure h e m p hm mp nD nDp nHD nHe nHep nHepp".split()


def comparisons(root, old, stage):
    data=indexed(stage/"analytic/results.csv",*KEY)
    grad=indexed(stage/"gradient/results.csv",*KEY)
    repeat=indexed(stage/"analytic/repeat.csv",*KEY)
    alt=indexed(stage/"gradient/repeat.csv",*KEY)
    failed=indexed(stage/"gradient/failures.csv",*KEY)
    assert not (stage/"analytic/failures.csv").exists()
    assert data.keys()==grad.keys()==repeat.keys() and len(data)==728
    assert alt.keys()|failed.keys()==data.keys() and alt.keys().isdisjoint(failed)
    for key,r in failed.items():
        assert r["reason"]=="no descent" and float(r["error"])>64*EPS
    for r in (*repeat.values(),*alt.values()):
        assert 0<=float(r["difference"])<=1e-10
    original=indexed(old/"shared/results.csv",*KEY)
    target=indexed(root/"ions/equilibrium/targets.csv","step","k")
    free=indexed(stage/"equilibrium.csv",*KEY,"helium")
    assert len(free)==1820
    for key,row in data.items():
        n,k,model=key
        N=float(target[n,k]["nH_tot"])
        a=numeric(row,("case",))
        g=numeric(grad[key],("case",))
        b=numeric(original[key],("case",))
        eq=numeric(free[*key,"true"],("case","helium"))
        assert a["T0"]==g["T0"]==b["T0"]==eq["T0"]
        diff=max(abs(a[name]/g[name]-1) for name in FIELDS)
        assert diff<=1e-10
        yield dict(step=n,k=k,case=model,primary=diff,pressure_check=a["pressure"]/g["pressure"]-1,
                   repeat=repeat[key]["difference"],spin_T=a["T"]/b["T"]-1,
                   spin_p=a["pressure"]/b["pressure"]-1,old_Hm=b["hm"]/N,Hm=a["hm"]/N,
                   H2p=2*a["mp"]/N,eq_T=a["T"]/eq["T"]-1,eq_p=a["pressure"]/eq["p"]-1,
                   eq_Hm=a["hm"]/(N*eq["hm"])-1,eq_H2p=a["mp"]/(N*eq["mp"])-1)


def terms(old,stage):
    trace=indexed(old/"hot/results.csv",*KEY)
    names=dict(Hm="mu_hm",H2p="mu_mp",Hp="mu_p",H2="mu_m")
    expected={(*key,s) for key in trace if key[-1]!="legacy" for s in names}
    for mode in ("hot","analytic"):
        rows=indexed(stage/(mode+"-terms.csv"),*KEY,"species")
        assert rows.keys()==expected and len(rows)==2912
        for (*key,s),row in rows.items():
            r=numeric(row,("case","species"))
            total=math.fsum(r[t] for t in ("mass","penalty","occupation","coul","hard"))
            assert abs(total-r["delta"])<=1024*EPS
            if mode=="hot":
                # The archived trace-state gradient omitted proton spin in H⁻.
                mu=float(trace[tuple(key)][names[s]])-(math.log(2) if s=="Hm" else 0)
                assert abs(mu-total)<=1024*EPS,(key,s,mu,total)


def timings(stage):
    data=indexed(stage/"bench/timing.csv","n","k","name","round")
    assert len(data)==24
    for n,k in (("287","8"),("292","1")):
        for method in ("gradient","analytic"):
            runs=[numeric(data[n,k,method,str(i)],("name",)) for i in range(1,7)]
            assert all(r["compile_time"]==0 and r["count"]==50 and r["seconds"]>0 for r in runs)
            yield dict(step=n,k=k,method=method,
                       median_us=statistics.median(r["seconds"]*1e6/r["count"] for r in runs),
                       bytes=statistics.median(r["bytes"]/r["count"] for r in runs))


def audit(root,tables,old,stage,out):
    a=list(hot(root,tables,stage/"analytic",common=True))
    g=list(hot(root,tables,stage/"gradient",common=True))
    assert len(a)==len(g)==672
    rows=list(comparisons(root,old,stage))
    terms(old,stage)
    cost=list(timings(stage))
    forces=[r for r in a if r["face"]==1]
    assert len(forces)==56
    for col in ("primary","pressure_check","repeat","spin_T","spin_p","eq_T","eq_p","eq_Hm","eq_H2p"):
        print(col,max(abs(float(r[col])) for r in rows))
    out.mkdir()
    save(out/"comparison.csv",rows)
    save(out/"forces.csv",forces)
    save(out/"performance.csv",cost)
    pulse=stage/"shared-pulse"
    assert (pulse/"initial.csv").read_bytes()==(old/"light/initial.csv").read_bytes()
    save(out/"pulse.csv",list(light(root,pulse)))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=6:
        raise SystemExit("Expected EARLY292 TABLES PRIOR STAGE NEW_DIRECTORY")
    audit(*map(Path,sys.argv[1:]))
