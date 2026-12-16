"""Offline H- and H2+ inventory test for the hot primordial mixture.

Hold the local temperature, HD, helium ions, D+ and excess chemical
potentials fixed. Re-solve hydrogen mass action and both conservation
equations. No output of this experiment can be used for a restart.
"""
import hashlib
import math
from pathlib import Path
import sys

from cloud_dissociation import C, KB, PLANCK, EV, partition
from check_scatter_window import rows, save


def pinned(directory,name,checksum):
    data=(directory/name).read_bytes()
    if hashlib.sha256(data).hexdigest()!=checksum:
        raise ValueError(f"Unexpected table {name}")
    return data.decode().splitlines()


def weight(j):
    return 2*(2*j+1)*(3 if j%2 else 1)


def bounds(directory):
    # Babb (2015), Table 1. Repeated photon energies sample the same
    # bound level. Use the binding wavenumber once per distinct (v,N).
    lines=pinned(directory,"apjs506839t1_mrt.txt",
                 "145fa371e8b35136266df0c1064f3c7ebd077c8b1a51da716eb3dd8b511134a2")
    data={}
    for line in lines[22:]:
        key=int(line[:2]),int(line[3:5])
        binding=float(line[17:25])
        assert data.setdefault(key,binding)==binding>0
    assert len(data)==337
    # Zammit et al. (2017), Table 3. The remaining bound states have
    # smaller binding at higher N for fixed v. Bound their weights
    # using dissociation and the last reported energy in each ladder.
    limits=pinned(directory,"apjaa9712t3_ascii.txt",
                  "035095cf72a76ba7f706b13e5c12e036cac656acb25c44a123a21944a4fc2fdb")
    lower,upper=[],[]
    ground=data[0,0]
    for v,line in enumerate(limits[6:26]):
        index,_,first,top,last,_,final=line.split()
        assert int(index)==v and -float(first)==data[v,0]
        last=int(last)
        assert -float(final)==data[v,last] and last<=int(top)
        for j in range(int(top)+1):
            if j<=last:
                low=high=ground-data[v,j]
                assert not j or data[v,j-1]>data[v,j]
            else:
                assert (v,j) not in data
                low,high=ground-data[v,last],ground
            lower.append((high*PLANCK*C,weight(j)))
            upper.append((low*PLANCK*C,weight(j)))
    assert len(lower)==len(upper)==423
    return lower,upper


def oscillator(t):
    # Exact same rotor and harmonic ladder as v1 and the pinned solver.
    # Quantify the part above Titan's isolated molecule binding energy.
    rot=total=0.
    for j in range(61):
        energy=43*j*(j+1)
        term=weight(j)*math.exp(-energy/t)
        first=max(0,math.ceil((2.65066*EV/KB-energy)/3305))
        rot+=term
        total+=term*math.exp(-first*3305/t)
    return rot/(-math.expm1(-3305/t)),total/rot


def balanced(r,z_ratio):
    """Number densities in cm^-3. z_ratio=0 removes both trace species."""
    htot=r["nH_tot"]-r["nHD"]
    Q=r["nHep"]+2*r["nHepp"]+r["nDp"]
    kion=math.exp(r["lnK_H"])
    kmol=math.exp(r["lnK"])
    am=math.exp(-r["lnK_Hm"]) if z_ratio else 0.
    ap=z_ratio*math.exp(-r["lnK_H2p"])
    # At fixed atomic H, charge neutrality gives one positive root.
    # (1 + am H) e² − Q e − Kion H (1 + ap H) = 0
    def species(h):
        a=1+am*h
        e=(Q+math.sqrt(Q*Q+4*a*kion*h*(1+ap*h)))/(2*a)
        hp=kion*h/e
        return h,hp,h*h/kmol,am*h*e,ap*h*hp,e

    # The hydrogen sum increases with H. The positive endpoint at htot
    # brackets the root. Stop at adjacent representable atomic densities.
    lo,hi=0.,htot
    while True:
        h=(lo+hi)/2
        if h==lo or h==hi:
            break
        _,hp,m,hm,mp,e=species(h)
        if math.fsum((h,hp,2*m,hm,2*mp))<htot:
            lo=h
        else:
            hi=h
    h,hp,m,hm,mp,e=species(hi)
    # Two constraints and four mass-action identities. Allow the final
    # bracket rounding and the short products used to recover species.
    assert abs(math.fsum((h,hp,2*m,hm,2*mp,-htot)))<=16*math.ulp(htot)
    assert abs(math.fsum((hp,mp,Q,-e,-hm)))<=16*math.ulp(e+hm)
    for x,y in ((hp*e,h*kion),(m*kmol,h*h),(hm,h*e*am),(mp,h*hp*ap)):
        assert abs(x-y)<=8*math.ulp(max(x,y))
    n=r["nH_tot"]
    return dict(H=h/n,Hp=hp/n,H2=2*m/n,Hm=hm/n,H2p=2*mp/n,e=e/n)


def compare(folder,tables):
    lower,upper=bounds(tables)
    centre={int(r["step"]):r for r in rows(folder/"central.csv")}
    for raw in rows(folder/"species.csv"):
        step,k=int(raw["step"]),int(raw["k"])
        if k!=1 and step!=max(centre):
            continue
        r={key:float(x) for key,x in raw.items()}
        t=r["T"]
        if k==1:
            assert t==float(centre[step]["T"]) and r["rho"]==float(centre[step]["rho"])
        # Evaluate across the full central history and the final profile.
        # Restrict the table sensitivity to gas hot enough to be outside
        # the shielding fit. Equilibrium need not hold in cooler gas.
        if t<=10000:
            continue
        native,above=oscillator(t)
        low,high=partition(t,lower),partition(t,upper)
        assert 0<low<=high
        for name,ratio in (("omitted",0.),("oscillator",1.),
                           ("bound_min",low/native),("bound_max",high/native)):
            yield dict(step=step,k=k,T=t,case=name,Z=native*ratio,
                       above_limit=above,**balanced(r,ratio))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected AUDITED_CHEMISTRY ION_TABLE_ROOT NEW_CSV")
    save(Path(sys.argv[3]),list(compare(*map(Path,sys.argv[1:3]))))
