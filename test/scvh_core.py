"""Independent pressure at the archived and re-equilibrated core temperatures."""
from bisect import bisect_right
import csv
import gzip
import hashlib
import math
from pathlib import Path
import sys

from check_mixed_lw import BASE, M_H, save
from check_finite_ions import EPS, indexed, numeric

CELL=Path(__file__).resolve().parents[1]/"docs/verification/primordial-cell"
CORE=BASE/"transition/mixed/early292"
TABLES={"h_tab_i.dat":"9b199919d995d8ca84d6aecc3b818aebb963d889a5c195e3ed55f2c26ecc5db0",
        "he_tab_i.dat":"799034124a7574e1f396ad7bd2b054d55a3c9b90e32b38b0b5f9124f4c532a55"}


def table(file,column=4):
    assert hashlib.sha256(file.read_bytes()).hexdigest()==TABLES[file.name]
    lines=iter(file.read_text().splitlines())
    data={}
    for header in lines:
        if not header.strip():
            continue
        t,n=header.split()
        pts=[list(map(float,next(lines).split())) for _ in range(int(n))]
        assert all(len(r)==11 for r in pts)
        pressure=[r[0] for r in pts]
        assert pressure==sorted(set(pressure))
        data[float(t)]=(pressure,[r[column-1] for r in pts])
    assert len(data)==63 and list(data)==sorted(data)
    return list(data),list(data.values())


def stencil(grid,x,size):
    k=bisect_right(grid,x)
    start=k-size//2
    assert 0<=start and start+size<=len(grid), (x,grid[0],grid[-1])
    nodes=range(start,start+size)
    return [(i,math.prod((x-grid[j])/(grid[i]-grid[j]) for j in nodes if i!=j)) for i in nodes]


def pressure(tables,X,T,rho,p0,size):
    # Add specific volumes at common pressure, before inverting for P.
    # Use a strict bracket with interior stencils, never a clipped endpoint.
    active=[(fraction,[(data[i],w) for i,w in stencil(grid,math.log10(T),size)])
            for fraction,(grid,data) in zip((X,1-X),tables,strict=True)]
    def volume(p):
        def logrho(planes):
            return math.fsum(w*math.fsum(v*values[j] for j,v in stencil(grid,p,size))
                             for (grid,values),w in planes)
        return math.fsum(mass*10**(-logrho(planes)) for mass,planes in active)
    a,b=math.log10(p0/2),math.log10(p0*2)
    va,vb=volume(a),volume(b)
    assert va>1/rho>vb
    while True:
        c=(a+b)/2
        if c in (a,b):
            return 10**c
        v=volume(c)
        assert vb<=v<=va or min(abs(v-va),abs(v-vb))<=64*EPS*v
        if v>1/rho:
            a,va=c,v
        else:
            b,vb=c,v


def equilibria(model):
    with gzip.open(CELL/model/"equilibrium.csv.gz","rt") as src:
        return {(r["step"],r["k"],r["case"]):numeric(r,("helium","case"))
                for r in csv.DictReader(src) if r["helium"]=="true" and r["case"] in ("bound_min","bound_max")}


def withheld(tables,states):
    # Check native grid nodes that bracket the entire comparison region.
    # Retain alternate planes on either or both axes, removing the target.
    temps,planes=tables[0]
    grid=planes[temps.index(4.5)][0]
    def span(axis,key):
        a,b=map(math.log10,(min(r[key] for r in states),max(r[key] for r in states)))
        return range(bisect_right(axis,a)-1,bisect_right(axis,b)+1)
    X=0.75
    for i in span(temps,"T"):
        for j in span(grid,"linear"):
            T,p=10**temps[i],10**grid[j]
            vol=0.
            for mass,(ts,data) in zip((X,1-X),tables,strict=True):
                assert ts[i]==temps[i] and data[i][0][j]==grid[j]
                vol+=mass*10**(-data[i][1][j])
            for label in ("T","P","TP"):
                ti=slice((i+1)%2,None,2) if "T" in label else slice(None)
                pj=slice((j+1)%2,None,2) if "P" in label else slice(None)
                sparse=[(ts[ti],[(ps[pj],v[pj]) for ps,v in data[ti]]) for ts,data in tables]
                linear,cubic=(pressure(sparse,X,T,1/vol,p,n) for n in (2,4))
                yield dict(removed=label,logT=temps[i],logP=grid[j],rho=1/vol,
                           linear=linear/p-1,cubic=cubic/p-1)


def run(root,out):
    tables=[table(root/name) for name in TABLES]
    cells=indexed(CORE/"ions/equilibrium/targets.csv","step","k")
    faces=indexed(CORE/"support/faces.csv","step","face")
    states,forces=[],[]
    for model in ("archive","spin","dissolution"):
        eq=equilibria(model) if model!="archive" else {}
        for case in (("bound_min","bound_max") if eq else ("stored",)):
            for step in range(279,293):
                group=[]
                for k in range(1,14):
                    key=str(step),str(k)
                    x=numeric(cells[key],("checkpoint",))
                    rho=x["rho"]
                    X=x["nH_tot"]*M_H/rho
                    assert 0<X<1
                    trial=eq[(*key,case)] if eq else x
                    if eq:
                        assert (trial["T0"],trial["p0"])==(x["T"],x["p"])
                    T,p=trial["T"],trial["p"]
                    linear,cubic=(pressure(tables,X,T,rho,p,n) for n in (2,4))
                    group.append(dict(step=step,k=k,model=model,case=case,rho=rho,X=X,T=T,
                                      p=p,linear=linear,cubic=cubic,bias=p/linear-1,
                                      spread=cubic/linear-1))
                states.extend(group)
                for a,b in zip(group,group[1:]):
                    face=a["k"]
                    r=numeric(faces[str(step),str(face)])
                    scale=4*math.pi*r["radius_cm"]**2/r["dual_g"]
                    rest=r["du_dt"]-scale*(r["p"]-r["p_right"])
                    acc={key:rest+scale*(a[key]-b[key]) for key in ("p","linear","cubic")}
                    forces.append(dict(step=step,face=face,model=model,case=case,stored=r["du_dt"],
                        gravity=r["gravity"],**acc))
    assert len(states)==910 and len(forces)==840
    out.mkdir()
    save(out/"cells.csv",states)
    save(out/"faces.csv",forces)
    save(out/"withheld.csv",list(withheld(tables,states)))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected SCVH95 NEW_OUT")
    run(*map(Path,sys.argv[1:]))
