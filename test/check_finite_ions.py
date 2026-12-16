"""Independently verify the finite ion inventory, energy, force and refinement results."""
import math
from pathlib import Path
import sys

from check_molecular_inventory import indexed, save
from check_ion_equilibrium import KB, excitation
from check_hot_ions import bounds

MODES = ("legacy", "original", "oscillator", "bound_min", "bound_max")
N = (1, 2, 4, 8, 16, 32, 64, 128, 256)
EPS = math.ulp(1.)


def numeric(row, skip=()):
    values = {k:float(v) for k,v in row.items() if k not in skip}
    assert all(map(math.isfinite, values.values()))
    return values


def check_conservation(r, base):
    h,e,m,p,hm,mp = (r[k] for k in ("nH","ne","nH2","nHp","nHm","nH2p"))
    he,i,j,D,dp,hd = (r[k] for k in ("nHe","nHep","nHepp","nD","nDp","nHD"))
    assert min(h,e,m,p,hm,mp,he,i,j,D,dp,hd)>0
    for terms,ref in (((h,p,2*m,hm,2*mp,hd),base["nH_tot"]),
                      ((he,i,j),base["nHe_tot"]),((D,dp,hd),base["nD_tot"]),
                      ((e,hm,-p,-mp,-i,-2*j,-dp),0.)):
        scale = ref or (e+hm)
        assert abs(math.fsum((*terms,-ref))) <= 128*EPS*scale


def inventory(r, base):
    check_conservation(r,base)
    assert 0<=r["err"]<=64*EPS
    assert all(0<=r[k]<=128*EPS for k in ("minus","plus","h2","hp","electron"))


def hot(parent, tables, path, *, common=False):
    saved = indexed(parent/"ions/equilibrium/targets.csv","step","k")
    faces = indexed(parent/"support/faces.csv","step","face")
    data = indexed(path/"results.csv","step","k","case")
    levels = dict(zip(MODES[-2:],bounds(tables),strict=True))
    modes=MODES[1:] if common else MODES
    assert len(data)==14*13*len(modes)
    for n in map(str,range(279,293)):
        for case in modes:
            last=None
            for k in map(str,range(1,14)):
                b=numeric(saved[n,k],("checkpoint",))
                r=numeric(data[n,k,case],("case",))
                b["nD_tot"]=math.fsum(b[a] for a in ("nD","nDp","nHD"))
                b["nHe_tot"]=math.fsum(b[a] for a in ("nHe","nHep","nHepp"))
                assert (r["T0"],r["p0"],r["u0"])==(b["T"],b["p"],b["u"])
                assert min(r["T"],r["pressure"])>0
                if common:
                    # The chemistry and the free energy should agree up to
                    # roundoff in logarithms of the final concentrations.
                    assert 0<=r["delta"]<=1024*EPS
                else:
                    # The diagnostic quotes chemical potentials to 0.0001 kT.
                    assert max(r["fd_hm"],r["fd_mp"])<=1e-5
                inventory(dict(r,nH=r["h"],ne=r["e"],nH2=r["m"],nHp=r["p"],nHm=r["hm"],nH2p=r["mp"]),b)
                model="original" if case=="legacy" else case
                assert abs(r["extra"]+1-excitation(r["T"],model,levels))<=128*EPS
                assert abs((r["energy"]-b["u"])*b["rho"]/(b["nH_tot"]*KB*b["T"]))<=128*EPS
                if last:
                    a,z=last
                    f=numeric(faces[n,str(int(k)-1)])
                    assert (f["p"],f["p_right"])==(a["p0"],r["p0"])
                    def pressure(field):
                        area=4*math.pi*f["radius_cm"]*f["radius_cm"]
                        return area*((a[field]+f["pt"])-(r[field]+f["pt_right"]))/f["dual_g"]
                    old,new=pressure("p0"),pressure("pressure")
                    assert old==f["pressure"]
                    yield dict(step=n,face=int(k)-1,case=case,T=a["T"],h2=2*a["m"]/z,h2p=2*a["mp"]/z,
                               ratio=new/(-f["gravity"]),original=f["du_dt"],response=f["du_dt"]+(new-old))
                last=(r,b["nH_tot"])


def compare(parent,path):
    saved=indexed(parent/"ions/equilibrium/targets.csv","step","k")
    ref=indexed(parent/"ions/equilibrium/equilibrium.csv","step","k","case","helium")
    data=indexed(path/"results.csv","step","k","case")
    alt=indexed(path/"repeat.csv","step","k","case")
    assert data.keys()==alt.keys() and not (path/"failures.csv").exists()
    for (n,k,case),r in data.items():
        a=alt[n,k,case]
        eq=ref[n,k,case,"true"]
        assert a["case"]==eq["case"]==case
        # Compare all 12 species, temperature and pressure. This is
        # the same reproducibility target as the parent thermal solve.
        assert 0<=float(a["difference"])<=1e-10
        N=float(saved[n,k]["nH_tot"])
        def error(i,j,scale=N):
            return float(r[i])/(scale*float(eq[j]))-1
        yield dict(step=n,k=k,case=case,T=error("T","T",1.),pressure=error("pressure","p",1.),
                   electron=error("e","e"),H2=error("m","m"),Hm=error("hm","hm"),
                   H2p=error("mp","mp"),start_difference=a["difference"])


def light(parent,path):
    base=numeric(indexed(path/"initial.csv")[()])
    coverage=numeric(indexed(parent/"dose/coverage.csv","k")["99",])
    assert all(base[k]==coverage[k] for k in ("T","dt","change"))
    data=indexed(path/"results.csv","mode","N","step")
    assert len(data)==3*sum(N)
    for mode in ("weak","lw","optical"):
        prev=None
        for count in N:
            for i in range(1,count+1):
                r=numeric(data[mode,str(count),str(i)],("mode",))
                assert r["time"]==base["dt"]*i/count
                inventory(r,base)
            # Use the final change in the directly affected species to
            # measure the order of time convergence at a common clock.
            monitor="nH2" if mode=="lw" else "nHm"
            value=r[monitor]/base[monitor]
            order=""
            if prev is not None:
                diff=value-prev
                if count>=4 and mode!="weak":
                    order=math.log2(abs(last/diff))
                    if count==256:
                        assert abs(order-1)<0.1
                last=diff
            prev=value
            yield dict(mode=mode,N=count,H2=r["nH2"]/base["nH2"]-1,Hm=r["nHm"]/base["nHm"]-1,
                       H2p=r["nH2p"]/base["nH2p"]-1,Hm_lag=r["nHm"]/r["hm_eq"]-1,order=order)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=7:
        raise SystemExit("Expected EARLY292 TABLES HOT LIGHT COMMON NEW_DIR")
    parent,tables,h,l,c,out=map(Path,sys.argv[1:])
    force=list(hot(parent,tables,h))
    shared=list(hot(parent,tables,c,common=True))
    comparison=list(compare(parent,c))
    steps=list(light(parent,l))
    out.mkdir()
    save(out/"forces.csv",force)
    save(out/"common.csv",shared)
    save(out/"comparison.csv",comparison)
    save(out/"pulse.csv",steps)
