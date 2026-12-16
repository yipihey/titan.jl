"""Independently reconstruct spatial transport, inventories and integrated LW exposure."""
import csv
import math
from pathlib import Path
import sys

from check_ion_dynamics import EPS, KB, SPECIES, material, numeric, rows, save, shell_volume
from check_ion_early import initial_inventory, timeline
from lw_budget import band

C=2.99792458e10
GROUPS=range(1,7)


def reconstructed(r,group,k,v):
    """Bounded van Leer energy at the outer face of shell k."""
    j=k if v>=0 else k+1
    center=lambda i:(r[i]+r[i+1])/2
    value=group[j]["E"]
    if 0<j<len(group)-1:
        l=(value-group[j-1]["E"])/(center(j)-center(j-1))
        h=(group[j+1]["E"]-value)/(center(j+1)-center(j))
        if min(l,h)>0 or max(l,h)<0:
            value+=2*l*(h/(l+h))*(r[k+1]-center(j))
    lo,hi=sorted((group[k]["E"],group[k+1]["E"]))
    return min(hi,max(lo,value))


def moment(r,k,gas,group,prior,dt,bg,*,motion=None):
    a=group[k]
    flux=a["F"]/C
    drift=0.
    if motion:
        mass,old,areas,v=motion
        area=areas[k+1]
        drift=v[k+1]*a["dipole"]/C
    if k==len(group)-1:
        b=a["surface"]
        terms=[flux,-b*a["E"],.5*b*bg,.25*bg,drift]
        pressure=a["f"]*a["E"]
    else:
        b=group[k+1]
        l,x,h=r[k:k+3]
        if not motion:
            area=4*math.pi*x*x
        dl,dr=gas[k]["rho"],gas[k+1]["rho"]
        ml,mr=mass[k:k+2] if motion else (dl*shell_volume(l,x),dr*shell_volume(x,h))
        cl,cr=a["chi"],b["chi"]
        avg=(cl*ml+cr*mr)/(ml+mr)
        z=(cl*ml+cr*mr)/(2*area)
        chi=avg if abs(cr/cl-1)<1e-4 else (avg+z*(cr-cl)/math.log(cr/cl))/(1+z)
        f=(a["f"]+b["f"])/2
        q=((h+x)/(l+x))**(.5*(3*f-1)/f)
        tau=.5*(dl*cl*(x-l)+dr*cr*(h-x))
        t=min(1.,max(0.,(tau-.1)/.9))
        w=1-t**3*(10+t*(-15+6*t))
        u=(ml+mr)/((dl+dr)*C*dt)
        previous=(ml+mr)/((old[k]["rho"]+old[k+1]["rho"])*C*dt) if motion else u
        if motion:
            assert math.isclose(chi,a["opacity"],rel_tol=32*EPS)
            face=reconstructed(r,group,k,v[k+1])
            fl,fr=a["f"],b["f"]
            thin=face*(fl+(fr-fl)*((x-(l+x)/2)/((x+h)/2-(l+x)/2)))
            thick=(mr*fl*a["E"]/q+ml*q*fr*b["E"])/(ml+mr)
            pressure=w*thin+(1-w)*thick
        drag=(ml+mr)*chi/2
        upwind=a if a["h"]>=0 else b
        terms=[(1-w)*s for s in (u*flux,-previous*prior/C,drag*flux,
            area*q*b["f"]*b["E"],-area*a["f"]*a["E"]/q)]
        terms.extend([w*area*flux,-w*area*a["h"]*upwind["E"],w*area*drift])
    if motion:
        work=area*v[k+1]*(pressure+(a["dipole"]-4/3*bg))
        assert math.isclose(work,a["work"],rel_tol=64*EPS),(k,work,a["work"])
    return abs(math.fsum(terms))/math.fsum(map(abs,terms)) if any(terms) else 0.


def records(folder,name):
    """Read large shell tables one row at a time, including continuation segments."""
    for path in folder if isinstance(folder,tuple) else (folder,):
        with (path/(name+".csv")).open() as f:
            yield from map(numeric,csv.DictReader(f))


def table(folder,name):
    return list(records(folder,name))


def audit(folder,data,rate,allowance=0.,line_steps=None):
    history=table(folder,"newton")
    n,N,dt=(history[0][s] for s in ("n","N","dt"))
    n,N=int(n),int(N)
    assert dt==data[n+1][1]/N
    snap=data[n][0]
    r=snap["r"]
    assert len(r)==101 and r[0]==0.
    before=table(folder,"start")
    assert len(before)==100
    for k,s in enumerate(before):
        init=initial_inventory(snap,k)
        assert all(s[j]==init[j] for j in s.keys() & init.keys())
        assert s["nHm"]==s["nH2p"]==0. and s["k"]==k+1
        assert s["ir_lo"]==snap["ir_lo"][k]
    base=list(map(material,before))
    bath={s["g"]:s["E"] for s in table(folder,"bath")}
    assert bath.keys()==set(GROUPS) and min(bath.values())>=0
    assert abs(sum(bath.values())/(4*5.670374419e-5/C*54.5**4)-1)<8*EPS
    energy={g:snap[f"E_{g}"] for g in GROUPS}
    flux={g:snap[f"F_{g}"][1:] for g in GROUPS}
    gas=iter(table(folder,"gas"))
    groups=iter(table(folder,"groups"))
    profile=[]
    steps=[]
    dose=[0.]*100
    escape=[0.]*6
    for i in range(1,N+1):
        iters=[a for a in history if a["i"]==i]
        if line_steps is not None:
            last,held=line_steps[i]
            iters=[a for a in iters if a["pass"]==last]
        assert [a["iter"] for a in iters]==list(range(len(iters)))
        assert all(a["score"]>b["score"] or a["merit"]>b["merit"] for a,b in zip(iters,iters[1:]))
        tol=1e-8
        assert iters[-1]["score"]<=max(tol,allowance)
        assert iters[-1]["other"]<=tol
        changed=[]
        after=[next(gas) for _ in before]
        current={g:[] for g in GROUPS}
        for k,s in enumerate(after):
            assert min(s[j] for j in (*SPECIES,"T","pressure","rho"))>0
            assert s["rho"]==before[k]["rho"]
            s.update(material(s))
            assert all(abs(s[j]/base[k][j]-1)<128*EPS for j in ("H","D","He")),(k,i)
            for g in GROUPS:
                v=next(groups)
                assert v["g"]==g and v["E"]>0 and v["chi"]>0
                assert 0<v["f"]<=1 and abs(v["h"])<=1 and 0<=v["surface"]<=1
                for item in (v,s):
                    assert tuple(item[j] for j in ("n","i","N","dt","k"))==(n,i,N,dt,k+1)
                current[g].append(v)
        stored=[]
        tails=[]
        thermal=[]
        emitted=[]
        local=[]
        for k,s in enumerate(after):
            V=shell_volume(*r[k:k+2])
            scale=s["rho"]*s["H"]*KB*before[k]["T"]
            thermal.append(V*scale)
            delta=[s["rho"]*(s["energy"]-before[k]["energy"])]
            tail=s["ir_lo"]-before[k]["ir_lo"]
            tails.append(V*tail)
            assert abs(s["ir_lo"])<=math.ulp(current[1][k]["E"])
            divs=[]
            errors=[]
            moments=[]
            streaming=[]
            for g in GROUPS:
                a=current[g][k]
                left=4*math.pi*r[k]**2*current[g][k-1]["F"] if k else 0.
                right=4*math.pi*r[k+1]**2*a["F"]
                flows=[dt*right/V,-dt*left/V]
                assert abs(math.fsum(flows)-a["div"])<=16*EPS*sum(map(abs,flows))
                values=[a["E"],-energy[g][k],a["absorption"],-a["emission"],-a["lines"],*flows]
                if g==1:
                    values.append(tail)
                errors.append(abs(math.fsum(values))/math.fsum(map(abs,values)))
                if errors[-1]>tol+32*EPS:
                    assert g==3 and errors[-1]<=allowance+32*EPS
                    assert all(10<=u["T"]<=1.e4 for u in (before[k],s))
                    assert dt*rate*max(a["E"],energy[g][k])*allowance<=tol
                    err=abs(math.fsum(values))
                    assert err<=tol*scale and err*rate*dt<=tol
                    changed.append((k+1,err/scale,err*rate*dt))
                delta.append(a["E"]-energy[g][k])
                divs.extend(flows)
                moments.append(moment(r,k,after,current[g],flux[g][k],dt,bath[g]))
                # At a thin inward face Titan uses the adjacent outer shell.
                upwind=a if a["F"]>=0 or k==99 else current[g][k+1]
                streaming.append(abs(a["F"])/(C*upwind["E"]))
                if k==99:
                    emitted.append(dt*right)
                    escape[g-1]+=dt*right
                if g==3:
                    lw_error=abs(math.fsum(values))
                    dose[k]+=dt*rate*a["E"]
            stored.extend(V*x for x in delta)
            line=0. if line_steps is None else dt*held[k]/V
            closure=abs(math.fsum(delta+divs+[tail,line]))/scale
            local.append(dict(n=n,N=N,i=i,k=k+1,T=s["T"],pressure=s["pressure"],
                h2=s["h2"],mp=s["mp"],e=s["e"],lw=current[3][k]["E"],dose=dose[k],
                relaxed=any(j==k+1 for j,_,_ in changed),lw_relative=errors[2],
                start_T=before[k]["T"],start_lw=energy[3][k],
                lw_error=lw_error,lw_thermal=lw_error/scale,lw_dose_error=lw_error*dt*rate,
                group=max(errors),moment=max(moments),total=closure,flux_ratio=max(streaming)))
        profile.extend(local)
        if line_steps is not None:
            emitted.append(dt*math.fsum(held))
        error=abs(math.fsum(stored+emitted+tails))
        assert abs(max(iters[-1]["other"],max(a["group"] for a in local))
                   -iters[-1]["score"])<=32*EPS
        assert bool(changed)==(iters[-1]["score"]>tol)
        assert max(a["total"] for a in local)<=tol+32*EPS
        assert max(a["moment"] for a in local)<32*EPS
        assert max(a["flux_ratio"] for a in local)<=1+32*EPS
        steps.append(dict(n=n,N=N,i=i,dt=dt,iterations=len(iters)-1,
            relaxed=len(changed),weak_thermal=max((a[1] for a in changed),default=0.),
            weak_exposure=max((a[2] for a in changed),default=0.),
            lw_largest=sum(a["row"]==14 for a in iters[:-1]),score=iters[-1]["score"],
            **{key:max(a[key] for a in local) for key in (
                "lw_thermal","lw_dose_error","group","moment","total","flux_ratio")},
            storage=math.fsum(stored+tails),surface=math.fsum(emitted),global_thermal=error/sum(thermal),
            without_tail=abs(math.fsum(stored+emitted))/sum(map(abs,emitted)),
            global_surface=error/sum(map(abs,emitted)),lw_escape=escape[2]))
        before=after
        energy={g:[a["E"] for a in current[g]] for g in GROUPS}
        flux={g:[a["F"] for a in current[g]] for g in GROUPS}
    assert next(groups,None) is next(gas,None) is None
    return steps,profile

CASES={"raw":(1,0.),"strict":(1,0.),"mid":(1,1e-7),"weak":(1,1e-6),
       "two":(2,0.),"half":(2,1e-6),"four":(4,0.),"quarter":(4,1e-6),"eight":(8,1e-6)}


def verify(series,path,out):
    data,cfg=timeline(series,254)
    rad=cfg["radiation"]
    assert rad["slab_flux"] and rad["slab_tie"] and rad["outer_bc"]=="cmb"
    assert (rad["t_cmb"],rad["flux_tie_lo"],rad["flux_tie_hi"])==(54.5,.1,1.)
    g,rate=band(rad["edges_ev"])
    assert g==3
    out.mkdir()
    records=[]
    differences=[]
    relaxed=[]
    for n in (254,260,292):
        runs={}
        for tag,(N,allowance) in CASES.items():
            folder=path/f"{tag}{n}"
            steps,profile=audit(folder,data,rate,allowance)
            assert len(steps)==N and steps[0]["n"]==n
            records.extend(dict(case=tag,**r) for r in steps)
            relaxed.extend(dict(case=tag,**r) for r in profile if r["relaxed"])
            runs[tag]=steps,profile
        for ref,name in (("raw","strict"),("strict","mid"),("strict","weak"),
                         ("two","half"),("four","quarter"),("weak","half"),
                         ("half","quarter"),("quarter","eight")):
            a,ap=runs[ref]
            b,bp=runs[name]
            # Compare every shared clock and every shell.
            stride=len(b)//len(a)
            pairs=[(s,bp[(s["i"]*stride-1)*100+int(s["k"])-1]) for s in ap]
            changes={v:max(abs(s[v]-t[v]) for s,t in pairs) for v in ("T","h2","mp","e","dose")}
            changes.update({v+"_rel":max(abs(s[v]/t[v]-1) for s,t in pairs)
                            for v in ("pressure","T","lw")})
            if stride==1:
                changes["exposure_gap"]=max(math.fsum(abs(s["lw"]-t["lw"])*a[0]["dt"]*rate
                    for s,t in pairs if s["k"]==k) for k in range(1,101))
                changes["relaxed_gap"]=max((abs(s["lw"]-t["lw"])*a[0]["dt"]*rate
                    for s,t in pairs if t["relaxed"]),default=0.)
            else:
                changes["exposure_gap"]=changes["relaxed_gap"]=""
            differences.append(dict(n=n,reference=ref,trial=name,
                before=sum(row["iterations"] for row in a),after=sum(row["iterations"] for row in b),
                changed=sum(row["relaxed"] for row in b),
                lw_escape_rel=abs(a[-1]["lw_escape"]/b[-1]["lw_escape"]-1),**changes))
    # The shortcut must be less consequential for the gas than
    # halving the step at the same resolution on this fixture.
    by_trial={(row["n"],row["trial"]):row for row in differences
              if row["reference"] in ("strict","two","four")}
    for row in differences:
        if row["reference"] in ("weak","half","quarter"):
            tolerance=by_trial[row["n"],row["reference"]]
            for key in ("h2","T","pressure_rel"):
                assert tolerance[key]<row[key],(row,key)
    save(out/"steps.csv",records)
    save(out/"relaxed.csv",relaxed)
    save(out/"differences.csv",differences)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected SERIES TRIALS NEW_OUT")
    verify(*map(Path,sys.argv[1:]))
