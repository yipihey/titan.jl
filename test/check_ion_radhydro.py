"""Verify the moving-mesh equations and quantify the cost of LW accuracy."""
import math
import sys
import tomllib
from decimal import Decimal as D, localcontext
from pathlib import Path
from check_ion_transport import (C, GROUPS, EPS, SPECIES, KB, band, moment, material,
                                 shell_volume, table, initial_inventory, timeline, save, records)
from check_ion_line_transport import passes
from check_ion_dynamics import audit, geometry

TOL=1.e-8


class GroupMismatch(AssertionError):
    """A reconstructed radiation energy residual exceeds its budget."""


def budget(folder,rate,allowance,zones):
    # Inspect every line iteration, including the discarded radiation fields.
    steps=table(folder,"newton")
    fields=records(folder,"lw")
    used=[]
    for j,s in enumerate(steps):
        if j+1<len(steps) and steps[j+1]["iter"]!=0:
            continue
        assert max(s["force"],s["other"])<=TOL
        for k in range(1,zones+1):
            x=next(fields)
            assert x["k"]==k and all(s[i]==x[i] for i in ("n","i","N","dt","pass"))
            d=x["dt"]*rate
            assert math.isclose(d,x["dose"],rel_tol=4*EPS)
            error=abs(x["residual"])/x["scale"]
            if error<=TOL:
                continue
            assert error<=allowance and 10<=min(x["T"],x["T0"])<=max(x["T"],x["T0"])<=1.e4
            estimate=max(x["E0"],x["E"])*d*allowance
            exposure=abs(x["residual"])*d
            thermal=abs(x["residual"])/x["thermal"]
            assert max(estimate,exposure,thermal)<=TOL
            used.append(dict(n=int(x["n"]),N=int(x["N"]),i=int(x["i"]),iteration=int(x["pass"]),
                             k=k,error=error,estimate=estimate,exposure=exposure,thermal=thermal))
    assert next(fields,None) is None
    return used


def work_divergence(a,left,k,area,v,mass,energy,dv,dt,volume):
    """Rebuild pressure and force work before scaling to energy density.

    Work terms of opposite sign can each exceed the flux by eight
    decades. Keep 50 digits through the face products and subtraction.
    """
    with localcontext() as ctx:
        ctx.prec=50
        def force(x,j):
            return D(mass)*D(v[j])*D(x["opacity"])*D(x["F"])/(2*D(C))
        net=D(area[k+1])*D(a["F"])+D(a["work"])+force(a,k+1)
        if left:
            net+=-D(area[k])*D(left["F"])-D(left["work"])+force(left,k)
        return float((net*D(dt)+D(energy)*D(mass)*D(dv))/D(volume))


def case(folder,n,N,data,cfg,halo,rate,allowance,*,schedule=None,inspect=None,precise=False,
         replay_work=None,inventory=initial_inventory):
    lines,summary=passes(folder,n,N,data,cfg,allowance,moving=True,schedule=schedule)
    snap=data[n][0]
    zones=len(snap["r"])-1
    used=budget(folder,rate,allowance,zones)
    initial=folder[0] if isinstance(folder,tuple) else folder
    base=table(initial,"start")
    assert len(base)==zones and snap["r"][0]==0. and abs(snap["u"][0])<sys.float_info.min
    for k,x in enumerate(base):
        init=inventory(snap,k)
        assert x["k"]==k+1
        assert all(x[j]==init[j] for j in x.keys() & init.keys())
        # Legacy imports have zero intermediates. Only a verified initial
        # inventory can supply nonzero values, checked against the CSV above.
        assert all(x[j]==init.get(j,0.) for j in ("nHm","nH2p"))
        assert x["ir_lo"]==snap["ir_lo"][k]
        x.update(material(x),r=snap["r"][k+1],u=snap["u"][k+1])
    mass=[s["rho"]*shell_volume(*snap["r"][k:k+2]) for k,s in enumerate(base)]
    bath={s["g"]:s["E"] for s in table(initial,"bath")}
    energy={g:snap[f"E_{g}"] for g in GROUPS}
    flux={g:snap[f"F_{g}"][1:] for g in GROUPS}
    gas,faces,groups,forces=(records(folder,name) for name in ("gas","faces","groups","forces"))
    profile=[]
    old=base
    for serial,s in enumerate(summary,1):
        n,i,N,dt=s["n"],s["i"],s["N"],s["dt"]
        _,held=lines[serial]
        def read(stream,k,g=None):
            a=next(stream)
            assert tuple(a[q] for q in ("n","N","i","dt","k"))==(n,N,i,dt,k+1)
            assert a.get("g")==g
            return a
        new=[]
        field={g:[] for g in GROUPS}
        for k in range(zones):
            b=read(gas,k)
            b.update(read(faces,k))
            assert b["r0"]==old[k]["r"] and b["u0"]==old[k]["u"]
            assert min(b[z] for z in (*SPECIES,"T","pressure","rho"))>0
            b.update(material(b))
            new.append(b)
            for g in GROUPS:
                a=read(groups,k,g)
                f=read(forces,k,g)
                assert a["E"]>0 and a["chi"]>0 and abs(a["h"])<=1 and 0<a["f"]<=1
                a.update(work=f["work"],opacity=f["chi"],dipole=f["dipole"])
                field[g].append(a)
        r0,u0=geometry(old)
        r,u=geometry(new)
        v=[(a+b)/2 for a,b in zip(u0,u)]
        area=[4*math.pi/3*(a*a+a*b+b*b) for a,b in zip(r0,r)]
        if replay_work:
            replay=replay_work(s,r,new,old,area,v,mass,dt,field,energy,flux,bath,held)
        loss=[]
        err=[]
        first=[]
        thermal=[]
        exposure=[]
        absorption=[]
        cool=[]
        storage=[]
        surface=[]
        for k,b in enumerate(new):
            V=mass[k]/b["rho"]
            motions=[field[g][k]["opacity"]*field[g][k]["F"]/C for g in GROUPS]
            assert abs(math.fsum(motions)-b["accel"])<=8*EPS*math.fsum(map(abs,motions))
            assert k<zones-1 or b["accel"]==0.
            thermal.append(mass[k]*base[k]["H"]*KB*old[k]["T"])
            tail=b["ir_lo"]-old[k]["ir_lo"]
            assert abs(b["ir_lo"])<=math.ulp(field[1][k]["E"])
            delta=[tail]
            total=[tail,dt*held[k]/V]
            for g in GROUPS:
                a=field[g][k]
                left=field[g][k-1] if k else None
                drift=energy[g][k]*mass[k]*b["dv"]/V
                face=[area[k+1]*a["F"],a["work"],.5*mass[k]*v[k+1]*motions[g-1]]
                if left:
                    face.extend([-area[k]*left["F"],-left["work"],
                                 .5*mass[k]*v[k]*left["opacity"]*left["F"]/C])
                terms=[dt*term/V for term in face]+[drift]
                bound=16*EPS*math.fsum(map(abs,terms))
                gross_error=abs(math.fsum(terms)-a["div"])
                exchange=[a["E"],-energy[g][k],a["absorption"],-a["emission"],-a["lines"]]
                scale=math.fsum(map(abs,exchange))+abs(terms[0])+(abs(terms[3]) if left else 0.)
                source=exchange+[tail if g==1 else 0.]
                if replay_work:
                    div=replay(k,g,source,scale)
                    gross_error=max(gross_error,abs(div-a["div"]))
                    rel=max(abs(math.fsum(source+[x])) for x in (div,a["div"]))/scale
                elif precise:
                    div=work_divergence(a,left,k,area,v,mass[k],energy[g][k],b["dv"],dt,V)
                    rel=max(abs(math.fsum(source+[x])) for x in (div,a["div"]))/scale
                else:
                    rel=abs(math.fsum(source+terms))/scale
                if not gross_error<=bound:
                    # A regression archive may specify exact expected failures.
                    # Ordinary verification stops immediately.
                    report=getattr(replay_work,"record_failure",None)
                    if report is None:
                        raise AssertionError((n,i,N,k+1,g,gross_error,bound))
                    report(s,k,g,gross_error,bound,div,field,flux,energy,area,v,old,new,mass)
                if not rel<=(max(TOL,allowance) if g==3 else TOL)+32*EPS:
                    raise GroupMismatch(n,i,N,k+1,g,rel)
                err.append(rel)
                motion=(mass,old,area,v)
                first.append(moment(r,k,new,field[g],flux[g][k],dt,bath[g],motion=motion))
                assert first[-1]<64*EPS,(k,g,first[-1])
                change=a["E"]-energy[g][k]
                delta.extend([change,drift])
                total.extend((change,div) if replay_work else (change,*terms))
                if k==zones-1:
                    surface.extend([dt*t for t in face[:2]])
            storage.append(V*math.fsum(delta))
            loss.append(math.fsum(total)*V/(dt*mass[k]))
            exposure.append(max(energy[3][k],field[3][k]["E"])*dt*rate)
            absorption.append(abs(field[3][k]["absorption"])*V/thermal[-1])
            if all(10<=x["T"]<=1.e4 for x in (old[k],b)):
                cool.append(k)
            profile.append(dict(i=i,k=k+1,T=b["T"],r=b["r"],u=b["u"],h2=b["h2"],
                                lw=field[3][k]["E"],exposure=field[3][k]["E"]*dt*rate))
        check=audit(old,new,base,mass,halo,cfg["hydro"],dt,loss,coupled=TOL,
                    observe_face=replay_work.face if replay_work else None)
        # Neither of these is a net rate. The first ignores shielding
        # and the second counts gross absorption before re-emission.
        for name,values in (("exposure",exposure),("absorption",absorption)):
            for suffix,indices in (("",range(zones)),("_cool",cool)):
                k=max(indices,key=values.__getitem__)
                s[name+suffix]=values[k]
                s[name+suffix+"_k"]=k+1
        s.update(check,group=max(err),moment=max(first),T=new[0]["T"],u=u[1],r=r[1],
                 radiation_erg=math.fsum(storage),surface_erg=math.fsum(surface),
                 lw_erg=dt*area[-1]*field[3][-1]["F"])
        if inspect:
            inspect(s,old,new,mass,field,held)
        old=new
        energy={g:[a["E"] for a in field[g]] for g in GROUPS}
        flux={g:[a["F"] for a in field[g]] for g in GROUPS}
    assert all(next(stream,None) is None for stream in (gas,faces,groups,forces))
    return summary,profile,used


def compare(n,reference,trial,a,b):
    x,first,_=a
    y,second,used=b
    factor=len(y)//len(x)
    pairs=[(p,second[100*(p["i"]*factor-1)+p["k"]-1]) for p in first]
    diffs={}
    for j in ("r","u","h2","T","lw"):
        value,k=max((abs(p[j]-q[j])/(q[j] if j in ("r","lw") else 1.),p["k"]) for p,q in pairs)
        diffs[j]=value
        diffs[j+"_k"]=k
    def escape(z):
        return math.fsum(a["lw_erg"] for a in z)
    def loss(z):
        return math.fsum(a["dt"]*a["L"] for a in z)
    return dict(n=n,reference=reference,trial=trial,N=len(x),parts=len(y),
                original=sum(s["work"] for s in x),work=sum(s["work"] for s in y),
                uses=len(used),**diffs,lw_escape=abs(escape(x)/escape(y)-1),
                line_escape=abs(loss(x)/loss(y)-1))


def study(series,bc,runs,out):
    data,cfg=timeline(series,254)
    halo=tomllib.loads(bc.read_text())["ext_halo"]
    index,rate=band(cfg["radiation"]["edges_ev"])
    assert index==3
    details=[]
    comparisons=[]
    relaxed=[]
    for n in (254,260,292):
        prior=None
        for N in ((1,2,4,8) if n==292 else (1,2,4)):
            for name,allowance in (("strict",0.),("guard",1.e-6),("reuse",0.)):
                if N==8 and name=="guard":
                    continue
                folder=runs/f"{name}-{n}-{N}"
                result=case(folder,n,N,data,cfg,halo,rate,allowance)
                summary,profile,used=result
                details.extend(dict(policy=name,**s) for s in summary)
                relaxed.extend(used)
                if name=="strict":
                    ref=result
                    if prior:
                        comparisons.append(compare(n,"strict","refine",prior,ref))
                else:
                    comparisons.append(compare(n,"strict",name,ref,result))
            prior=ref
    out.mkdir()
    save(out/"steps.csv",details)
    save(out/"comparisons.csv",comparisons)
    save(out/"relaxed.csv",relaxed)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected SERIES BOUNDARY_FILE RUNS NEW_OUT")
    study(*map(Path,sys.argv[1:]))
