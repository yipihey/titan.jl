"""At each archived (rho,u), solve for log T and log P in the v1 H/He tables."""
import math
from pathlib import Path
import sys

from scvh_core import CORE, M_H, TABLES, indexed, numeric, save, stencil, table

# FreeEnergyEOS.u_offset per unit H mass fraction, cgs.
OFFSET=(13.59843449+4.478007/2)*1.602176634e-12/M_H


def basis(grid,x,size):
    weights=stencil(grid,x,size)
    for i,w in weights:
        # Differentiate the Lagrange products directly, including at a node.
        others=[j for j,_ in weights if j!=i]
        slope=math.fsum(math.prod((x-grid[k])/(grid[i]-grid[k]) for k in others if k!=j)
                        /(grid[i]-grid[j]) for j in others)
        yield i,w,slope


def mixture(pair,X,t,p,size,sign):
    # sign -1 gives the specific volume from log rho. +1 gives energy.
    value=dt=dp=0.
    for fraction,(grid,data) in zip((X,1-X),pair,strict=True):
        v=a=b=0.
        for i,w,dw in basis(grid,t,size):
            ps,column=data[i]
            for j,z,dz in basis(ps,p,size):
                v+=w*z*column[j]
                a+=dw*z*column[j]
                b+=w*dz*column[j]
        part=fraction*10**(sign*v)
        value+=part
        dt+=part*sign*a
        dp+=part*sign*b
    return math.log10(value),dt/value,dp/value


def invert(tables,X,t,p,rho,u,size):
    target=math.log10(u+X*OFFSET)
    for iteration in range(20):
        v,vt,vp=mixture(tables[4],X,t,p,size,-1)
        e,et,ep=mixture(tables[6],X,t,p,size,1)
        dv,de=v+math.log10(rho),e-target
        det=vt*ep-vp*et
        assert vp<0 and det>0  # positive compressibility and isochoric heat capacity
        err=max(abs(dv),abs(de))
        if err<=32*math.ulp(target):
            return 10**t,10**p,err,iteration
        t-=(ep*dv-vp*de)/det
        p-=(vt*de-et*dv)/det
    raise AssertionError((rho,u,err))


def evaluate(r,tables,step,k):
    T,p,rho,u=r["T"],r["p"],r["rho"],r["u"]
    X=r["nH_tot"]*M_H/rho
    assert 0<X<1 and u+X*OFFSET>0
    args=tables,X,math.log10(T),math.log10(p),rho,u
    tl,pl,el,il=invert(*args,2)
    tc,pc,ec,ic=invert(*args,4)
    return dict(step=step,k=k,rho=rho,X=X,u=u,offset=X*OFFSET,T=T,p=p,
        T_linear=tl,linear=pl,T_cubic=tc,cubic=pc,err_linear=el,err_cubic=ec,
        iterations_linear=il,iterations_cubic=ic)


def history(tables,file,out):
    # The two overlapping restarts at 279 and 280 have identical gas
    # fields but different parent records. Validate all numerical fields.
    states=indexed(file,"step","k")
    original=indexed(CORE/"ions/equilibrium/targets.csv","step","k")
    species=indexed(CORE/"ions/tables/species.csv","step","k")
    assert len(states)==5800 and states.keys()==species.keys()
    for key,x in states.items():
        assert all(x[q]==species[key][q] for q in ("rho","T","nH2","nHp","nHe","nH_tot"))
        if key in original:
            assert original[key]==dict(x,checkpoint=original[key]["checkpoint"])
    series=[]
    for step in range(235,293):
        row=states[str(step),"1"]
        r=numeric(row,("checkpoint",))
        if step==235:
            # First pressure interval has no left neighbour for the cubic.
            rho,u,T,p=r["rho"],r["u"],r["T"],r["p"]
            X=r["nH_tot"]*M_H/rho
            tl,pl,err,it=invert(tables,X,math.log10(T),math.log10(p),rho,u,2)
            assert 4<math.log10(pl)<4.2
            state=dict(step=step,k=1,rho=rho,X=X,u=u,offset=X*OFFSET,T=T,p=p,
                       T_linear=tl,linear=pl,T_cubic="",cubic="",err_linear=err,
                       err_cubic="",iterations_linear=it,iterations_cubic="")
        else:
            state=evaluate(r,tables,step,1)
        series.append(dict(**state,H2=2*r["nH2"]/r["nH_tot"],checkpoint=row["checkpoint"]))
    save(out,series)


def run(root,targets,out):
    tables={col:[table(root/name,col) for name in TABLES] for col in (4,6)}
    states=indexed(CORE/"ions/equilibrium/targets.csv","step","k")
    faces=indexed(CORE/"support/faces.csv","step","face")
    results=[]
    for step in range(279,293):
        group=[]
        for k in range(1,14):
            r=numeric(states[str(step),str(k)],("checkpoint",))
            group.append(evaluate(r,tables,step,k))
        for a,b in zip(group,group[1:]):
            face=a["k"]
            f=numeric(faces[str(step),str(face)])
            assert (a["p"],b["p"])==(f["p"],f["p_right"])
            scale=4*math.pi*f["radius_cm"]**2/f["dual_g"]
            def rate(key):
                return f["du_dt"]+scale*((a[key]-a["p"])-(b[key]-b["p"]))
            a.update(stored=f["du_dt"],a_linear=rate("linear"),a_cubic=rate("cubic"))
        group[-1].update(stored="",a_linear="",a_cubic="")
        results.extend(group)
    assert len(results)==182
    save(out/"energy.csv",results)
    history(tables,targets,out/"history.csv")


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected SCVH95 TARGETS DIRECTORY")
    run(*map(Path,sys.argv[1:]))
