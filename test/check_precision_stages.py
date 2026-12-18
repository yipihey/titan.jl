"""Audit both TR stages and the backward Euler controls at the same clock."""
from itertools import product
from math import fsum, isfinite, pi, sqrt, ulp
from pathlib import Path
import sys

from cloud_ledger_balance import rows
from cloud_prefix import pinned_provenance
from compare_projection_window import records, save
from check_hot_chemistry import initial_inventory
from check_lw_shells import K, M_H, band, shield
from check_precision_chemistry import support
from compare_cloud_forces import snapshot
from refinement_cost import stamp

SPECIES=("nH","ne","nH2","nHp","nD","nDp","nHD","nHe","nHep","nHepp","nHm","nH2p")
GROUPS=tuple(f"E{g}" for g in range(1,7))
C2=(1-(2-sqrt(2)))/sqrt(2)
COUNT=101


def groups(file,key):
    data={}
    for r in records(file):
        name=(r.pop("id"),r.pop(key))
        block=data.setdefault(name,[])
        assert int(r.pop("k"))==len(block)+1
        block.append({k:float(v) for k,v in r.items()})
    assert all(len(block)==COUNT for block in data.values())
    return data


def budgets(r):
    return (fsum((r["nH"],r["nHp"],2*r["nH2"],r["nHD"],r["nHm"],2*r["nH2p"])),
            fsum((r["nD"],r["nDp"],r["nHD"])),fsum((r["nHe"],r["nHep"],r["nHepp"])))


def inventory(r,first):
    values=[abs(a-b)/b for a,b in zip(budgets(r),budgets(first),strict=True)]
    pos=fsum((r["nHp"],r["nHep"],2*r["nHepp"],r["nDp"],r["nH2p"]))
    values.append(abs(pos-r["ne"]-r["nHm"])/pos)
    return max(values)


def physical(r,initial):
    assert all(isfinite(v) for v in r.values())
    assert min(r[k] for k in SPECIES+GROUPS+("T","p"))>0 and r["rho"]==initial["rho"]
    return inventory(r,initial)


def compare_fields(ends,control,snap,dt,out):
    """Hold the fine endpoint gas and column fixed for the forward LW term."""
    g,c=band(snap.config["radiation"]["edges_ev"])
    assert g==3
    radius=snap.state["r"]
    column=0.
    doses=[0.]*COUNT
    for i in reversed(range(COUNT)):
        r=control[i]
        column+=r["nH2"]*(radius[i+1]-radius[i])
        doses[i]=dt*c*shield(column,sqrt(K*r["T"]/M_H)*1e-5)
    fields=[]
    sensitivities=[]
    for (method,n),state in ends.items():
        if method!="be" or state is control:
            continue
        for key in SPECIES+GROUPS:
            relative=[]
            scaled=[]
            for i,(a,b) in enumerate(zip(state,control,strict=True)):
                delta=abs(a[key]-b[key])
                unit=budgets(b)[0]
                if key in GROUPS:
                    unit*=K*b["T"]
                relative.append(delta/b[key])
                scaled.append(delta/unit)
            fields.append(dict(parts=n,field=key,relative=max(relative),k=1+relative.index(max(relative)),
                               scaled=max(scaled),shell=1+scaled.index(max(scaled))))
        for i,(a,b,d) in enumerate(zip(state,control,doses,strict=True),1):
            delta=abs(a["E3"]-b["E3"])
            sensitivities.append(dict(parts=n,k=i,delta=delta,unshielded=dt*c*delta,
                                      shielded=d*delta,per_H=d*delta*2*b["nH2"]/budgets(b)[0]))
    save(out/"fields.csv",fields)
    save(out/"lw.csv",sensitivities)


def check_probe(root,dt,start,ends):
    probes=list(records(root/"probe.csv"))
    tests=((dt,1.),(dt,0.),(dt,2.),(1.,1.),(1e-10,1.),(1e-14,1.))
    for r,(span,factor) in zip(probes,tests,strict=True):
        assert (float(r["dt"]),float(r["factor"]))==(span,factor)
        old=float(r["old_ne"])
        mid=float(r["mid_ne"])
        internal=float(r["internal_ne"])
        assert old==start[20]["ne"] and internal==mid+(mid-old)
        assert min(mid,float(r["be_ne"]),float(r["end_ne"]))>0
        if int(r["shell"]):
            assert int(r["shell"])==21 and r["field"]=="ne" and internal==float(r["first"])<0
            assert int(r["bdf_iter"])==0 and r["be_ne"]==r["end_ne"]
        else:
            assert internal>0 and r["field"]=="none" and int(r["bdf_iter"])>0
    assert float(probes[0]["be_ne"])==ends["be",1][20]["ne"]
    assert float(probes[1]["be_F"])>float(probes[0]["be_F"])>0>float(probes[2]["be_F"])


def audit(root,mass,ref,out):
    first=1308
    pin=mass/"pin"
    pinned_provenance(mass,pin/"prefix.sha256",[first,1328])
    diag=list(rows(pin/"diagnostics.csv"))
    dt=next(r["dt_s"] for r in diag if r["step"]==1328)
    snap=snapshot(mass,1328,anchor=(first,stamp(diag[0],"time")))
    states=groups(root/"profiles.csv","stage")
    terms=groups(root/"residuals.csv","name")
    seq=iter(records(root/"steps.csv"))
    start=states.pop(("initial","start"))
    raw=[x for x in rows(ref/"species.csv") if x["step"]==1328]
    assert len(raw)==COUNT
    s=snap.state
    for i,r in enumerate(start):
        expected=initial_inventory(s,i)
        expected["nD"]=expected["nH_tot"]*expected["d_over_h"]*(1-s["x_chem_5"][i]-s["x_chem_6"][i])
        assert r["nD"]==expected["nD"]
        assert all(r[k]==expected[k] for k in ("T","rho","nH","nH2","nHp","nHe","nHep","nHepp","ne","nDp","nHD"))
        assert r["nHm"]==r["nH2p"]==0
        assert r["lo"]==s["ir_lo"][i] and all(r[g]==s["E_"+g[-1]][i] for g in GROUPS)
    reports=[]
    ends={}
    for n,method in product((1,2,4,8),("tr","be")):
        old=start
        for j in range(1,n+1):
            tag=f"{method}-{n}-{j}"
            h=dt/n
            line=next(seq)
            assert (line["id"],int(line["parts"]),int(line["j"]),float(line["dt"]))==(tag,n,j,h)
            be=line["be"]=="true"
            new=states.pop((tag,"end"))
            tr=method=="tr"
            invalid=[]
            checks=[]
            attempts=[]
            if tr:
                mid=states.pop((tag,"midpoint"))
                internal=states.pop((tag,"internal"))
                rates=terms.pop((tag,"tr"))
                attempts.append(rates)
                for k,(a,b,c) in enumerate(zip(old,mid,internal,strict=True),1):
                    checks.append(physical(b,start[k-1]))
                    for key in SPECIES+GROUPS+("energy",):
                        if key=="E1":
                            # Compare both words together at the scale
                            # of the stored high word.
                            delta=fsum((c[key],c["lo"],a[key],a["lo"],-2*b[key],-2*b["lo"]))
                            assert abs(delta)<=4*ulp(max(a[key],b[key]))
                        else:
                            assert c[key]==b[key]+(b[key]-a[key])
                        if key!="energy" and c[key]<=0:
                            invalid.append((k,key,c[key]))
                assert be==bool(invalid)
                if invalid:
                    assert invalid[0]==(int(line["shell"]),line["field"],float(line["value"]))
                else:
                    checks.extend(inventory(r,a) for r,a in zip(internal,start,strict=True))
            else:
                assert be
            final=terms.pop((tag,"be" if be else "bdf"))
            attempts.append(final)
            for block in attempts:
                assert block[0]["inner"]==0
                assert all(a["outer"]==b["inner"] for a,b in zip(block,block[1:]))
                for i,r in enumerate(block):
                    a,b=s["r"][i:i+2]
                    v=(4*pi/3)*(b-a)*(a*a+a*b+b*b)
                    assert abs(r["volume"]-v)<=8*ulp(v)
                    assert r["mass"]==r["volume"]*start[i]["rho"]
                    assert all(isfinite(x) for x in r.values())
                assert max(t["defect"] for t in block)<=1e-8
                assert max(t["inventory"] for t in block)<=16*ulp(1.)
            energy=[]
            for i,(a,b,t) in enumerate(zip(old,new,final,strict=True)):
                checks.append(physical(b,start[i]))
                delta=fsum([(b["energy"]-a["energy"])*a["rho"],b["lo"],-a["lo"]]+
                           [b[k]-a[k] for k in GROUPS])
                def div(r):
                    return (r["outer"]-r["inner"])/r["volume"]
                net=div(t) if be else (1-C2)*div(rates[i])+C2*div(t)
                energy.append(abs(delta+h*net)/(budgets(a)[0]*K*a["T"]))
            assert max(checks)<=64*ulp(1.)
            assert max(energy)<=2e-8
            reports.append(dict(id=tag,dt=h,backward=be,bad_species=sum(k in SPECIES for _,k,_ in invalid),
                          bad_bands=sum(k in GROUPS for _,k,_ in invalid),
                          iterations=sum(int(block[0]["iter"]) for block in attempts),
                          energy=max(energy),inventory=max(checks),ne21=new[20]["ne"],T21=new[20]["T"]))
            old=new
        ends[method,n]=old
        if method=="be" and all(r["backward"] for r in reports[-2*n:-n]):
            assert old==ends["tr",n]
    assert not states and not terms and next(seq,None) is None
    control=ends["be",8]
    check_probe(root,dt,start,ends)
    compare_fields(ends,control,snap,dt,out)
    table=[]
    for (method,n),state in ends.items():
        value=support(1328,snap,raw,method,[v["p"] for v in state],state[0]["T"],2*state[0]["nH2p"]/budgets(start[0])[0])
        def maximum(name):
            return max((abs(a[name]/b[name]-1),i) for i,(a,b) in enumerate(zip(state,control,strict=True),1))
        dp,kp=maximum("p")
        dT,kt=maximum("T")
        table.append(dict(parts=n,**value,dp=dp,kp=kp,dT=dT,kT=kt,ne21=state[20]["ne"]))
    save(out/"steps_checked.csv",reports)
    save(out/"refinement.csv",table)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected WINDOW MASS IONS OUTPUT with assertions enabled")
    audit(*map(Path,sys.argv[1:]))
