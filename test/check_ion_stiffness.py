"""Verify mechanical response, probe published compositions and compare v1's ion sum."""
from collections import Counter
import csv
import gzip
import math
from pathlib import Path
import sys

from check_ion_sound import KB, M_H, EV, BOHR
from check_mixed_lw import rows, save
from pimc_reference import samples
from scvh_core import CELL, CORE, EPS, indexed, numeric

CHARGE=4.80320471257e-10
ME=9.1093837015e-28
HBAR=6.62607015e-27/(2*math.pi)
PARTS=("heavy","electron","internal","occupation","dissolution","sphere","repulsion","ee","ii","ie")
ID=("step","kzone","radius","T0","dissolve")


def archive(name):
    with gzip.open(CELL/"sound"/(name+".csv.gz"),"rt") as f:
        return list(csv.DictReader(f))


def match(a,b):
    # The response checks use the 1e-11 chemical-equilibrium solver
    # scale. They are algebraic identities between two eliminations.
    assert abs(a-b)<=1e-11*max(1.,abs(a),abs(b)),(a,b)


def plasma(a,nh):
    ne=nh*a["e"]
    radius=(3/(4*math.pi*ne))**(1/3)
    theta=KB*a["T"]
    p=HBAR*(3*math.pi**2*ne)**(1/3)
    for key,x in (("rs",radius/BOHR),("ge",CHARGE**2/(theta*radius)),("t",theta*2*ME/p**2)):
        assert math.isclose(x,a[key],rel_tol=64*EPS)


def response(path,targets):
    core={(x["step"],x["k"],x["dissolve"]):x for x in archive("published") if x["phase"]=="core"}
    pure={(x["rs"],x["T"],x["dissolve"]):x for x in archive("isochores")}
    parts=iter(rows(path/"terms.csv"))
    for sample in rows(path/"response.csv"):
        a=numeric(sample,("dissolve",))
        d=sample["dissolve"]
        if a["step"]==0:
            b=pure.pop((sample["radius"],sample["T0"],d))
            nh=a["rho"]/M_H
            match(a["held"],float(b["held_gamma"]))
        else:
            key=sample["step"],sample["kzone"]
            b=core.pop((*key,d))
            nh=float(targets[key]["nH_tot"])
        for name in ("gamma","P","H2p","T"):
            match(a[name],float(b[name]))
        plasma(a,nh)
        match(a["scale"],a["P"]/(nh*KB*a["T"]))
        assert a["k"]>0 and a["scale"]>0
        match(a["slope"],-a["drive"]/a["k"])
        match(a["loss"],a["drive"]**2/(a["k"]*a["scale"]))
        match(a["held"]-a["loss"],a["gamma"])
        group={}
        for term in PARTS:
            r=next(parts)
            assert r["term"]==term and all(r[q]==sample[q] for q in ID)
            t=group[term]=numeric(r,(*ID,"term"))
            match(t["gamma"],t["held"]+t["coupling"]*a["slope"]/a["scale"])
        for k,ref in (("pressure",1.),("stiffness",a["k"]),("coupling",a["drive"]),
                      ("held",a["held"]),("gamma",a["gamma"])):
            match(math.fsum(y[k] for y in group.values()),ref)
        sums={}
        for k in ("pressure","stiffness","coupling","gamma"):
            sums["coulomb_"+k]=math.fsum(group[q][k] for q in ("ee","ii","ie"))
        yield {**sample,**sums}
    assert not core and not pure and next(parts,None) is None


def compression(file,summary):
    def key(r):
        return tuple(r[k] for k in ("step","k","radius","T0","sum","dissolve"))
    slopes={key(dict(r,k=r["kzone"],sum="published")):float(r["slope"]) for r in summary}
    base={key(r):float(r["gamma"]) for r in rows(file) if r["phase"]=="scan" or
          (r["phase"]=="core" and int(r["k"])<=2)}
    assert len(base)==436
    spacings=(2.5e-5,1.25e-5)
    pending={(k,h) for k in base for h in spacings}
    for r in rows(Path(str(file)+".check")):
        k,h=key(r),float(r["h"])
        pending.remove((k,h))
        gamma=float(r["gamma"])
        slope=float(r["slope"])
        assert gamma*base[k]>0 and math.isfinite(slope)
        # A central difference has O(h²) truncation and the energy
        # solves have 1e-12 residuals before division by h. Also
        # compare the measured errors at both spacings in the archive.
        bound=h*h+1e-12/h
        assert abs(gamma-base[k])<=bound
        if r["sum"]=="published":
            assert abs(slope-slopes[k])<=bound
    assert not pending


def benchmark(file,pdf,targets):
    refs={(r["rs"],r["T"]):r for r in samples(pdf,clusters=True)}
    assert len(refs)==44 and sum("Hp" in r for r in refs.values())==38
    control={(x["step"],x["k"],x["rs"],x["T0"],x["phase"],x["dissolve"]):x
             for x in archive("published")}
    sources=indexed(CORE/"support/faces.csv","step","face")
    phases=Counter()
    grid={m:set() for m in ("published","trace")}
    core={}
    output=[]
    for row in rows(file):
        a=numeric(row,("phase","sum","dissolve"))
        mode=row["sum"],row["dissolve"]
        phase=row["phase"]
        assert mode[0] in ("trace","published") and mode[1] in ("true","false")
        phases[(*mode,phase)]+=1
        key=tuple(row[k] for k in ("step","k","radius","T0","phase","dissolve"))
        assert key not in grid[mode[0]]
        grid[mode[0]].add(key)
        if mode[0]=="published":
            old=control.pop(key,None)
            if phase=="scan":
                assert old is None and a["radius"]==2.6 and a["T0"] in range(12500,22501,125)
            elif old:
                for k in ("P","T","H2p","u","gamma"):
                    match(a[k],float(old[k]))
            else:
                # The earlier benchmark sampled five of the 40 points.
                assert phase in ("temperature","energy")
        assert min(a[k] for k in ("T","P","cv","e","H","H2","Hp","Hm","H2p"))>0
        assert a["err"]<=1e-11 and abs(a["pressure_error"])<=1e-11
        if phase=="core":
            key=row["step"],row["k"]
            r=targets[key]
            plasma(a,float(r["nH_tot"]))
            assert abs(a["energy_error"])<=2e-11
            match(sum(a[k] for k in ("H","H2","Hp","Hm","H2p"))+float(r["nHD"])/float(r["nH_tot"]),1.)
            core[(*mode,*key)]=a
            continue
        plasma(a,a["rho"]/M_H)
        match(a["e"],a["Hp"]+a["H2p"]/2-a["Hm"])
        match(sum(a[k] for k in ("H","H2","Hp","Hm","H2p")),1.)
        if phase=="scan":
            assert a["T"]==a["T0"]
            continue
        r=refs[a["radius"],a["T0"]]
        assert r["T"]>=5040
        if phase=="temperature":
            assert a["T"]==r["T"]
        else:
            assert phase=="energy" and abs(a["energy_error"])<=2e-11
        delta={k+"_error":a[k]-r[k] if phase=="temperature" and k in r else ""
               for k in ("Hp","H","H2")}
        output.append(dict(rs=r["rs"],T=r["T"],phase=phase,ion_sum=mode[0],dissolve=mode[1],
                           pressure=a["P"]/1e10/r["P"]-1,energy=a["u"]*M_H/EV-r["E"],
                           H2p=a["H2p"],Hm=a["Hm"],**delta))
    assert not control and len(phases)==16
    assert grid["trace"]==grid["published"]
    forces=[]
    for method in ("published","trace"):
        for dissolve in ("false","true"):
            for phase,n in (("core",182),("temperature",40),("energy",40),("scan",81)):
                assert phases[method,dissolve,phase]==n
            for step in map(str,range(279,293)):
                x,y=(core[method,dissolve,step,k] for k in ("1","2"))
                f=numeric(sources[step,"1"])
                change=math.fsum((x["P"],-y["P"],-f["p"],f["p_right"]))
                acc=f["du_dt"]+4*math.pi*f["radius_cm"]**2*change/f["dual_g"]
                forces.append(dict(step=step,ion_sum=method,dissolve=dissolve,T=x["T"],P=x["P"],
                                   H2p=x["H2p"],gamma=x["gamma"],first_face=acc))
    return output,forces


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected SPLIT TRIAL PIMC_PDF NEW_OUT")
    split,trial,pdf,out=map(Path,sys.argv[1:])
    targets=indexed(CORE/"ions/equilibrium/targets.csv","step","k")
    summary=list(response(split,targets))
    test,forces=benchmark(trial,pdf,targets)
    compression(trial,summary)
    out.mkdir()
    save(out/"response.csv",summary)
    save(out/"comparison.csv",test)
    save(out/"forces.csv",forces)
