"""Reconstruct all H₂ power passes and the joint gas plus six-group energy budget."""
from pathlib import Path
import json
import sys
import math
from check_ion_transport import audit, band, table, records as read_rows, save, shell_volume, timeline, EPS

CASES={"one":(1,0.),"weak":(1,1e-6),"two":(2,0.),
       "half":(2,1e-6),"four":(4,0.),"quarter":(4,1e-6)}


def passes(folder,n,N,data,cfg,allowance,*,moving=False,schedule=None):
    r=data[n][0]["r"]
    V=list(map(shell_volume,r[:-1],r[1:]))
    tol=cfg["solver"]["h2_coupling_tol"]
    history=read_rows(folder,"newton")
    power=read_rows(folder,"power")
    iters=read_rows(folder,"iterations")
    final={}
    held=[0.]*len(V)
    records=[]
    if schedule is None:
        schedule=[(i,N) for i in range(1,N+1)]
    origin=n
    for serial,key in enumerate(schedule,1):
        n,i,N=key if len(key)==3 else (origin,*key)
        dt=data[n+1][1]/N
        work=0
        for j in range(1,cfg["solver"]["newton_max_iter"]+1):
            it=next(iters)
            def check(row):
                assert tuple(row[v] for v in ("n","N","dt","i","pass"))==(n,N,dt,i,j)
            check(it)
            assert it["max_dp"]<1e-12 and it["rays"]==len(V) and it["bins"]>0
            for k in range(int(it["iter"])+1):
                step=next(history)
                check(step)
                assert step["iter"]==k
            work+=int(it["iter"])
            assert step["score"]<=max(allowance,1e-8) and step["other"]<=1e-8
            fresh=[]
            errors=[]
            thermal=[]
            gross=[]
            flux=0.
            for k,v in enumerate(V):
                p=next(power)
                check(p)
                if moving:
                    v=p["volume"]
                    assert v>0
                assert p["k"]==k+1 and p["held"]==held[k] and p["inner"]==flux
                flux=p["outer"]
                f=flux-p["inner"]
                fresh.append(f)
                gross.append((abs(p["emission"])+abs(p["absorption"]))*v)
                errors.append(abs((p["emission"]-p["absorption"])*v-f))
                thermal.append(abs((f-held[k])*dt/v)/(5/3*p["pressure"]))
            assert flux==it["L"]
            norm=math.fsum(map(abs,fresh))
            relative=math.fsum(abs(a-b) for a,b in zip(held,fresh))/norm
            closure=math.fsum(errors)/norm
            for field,value in (("relative",relative),("thermal",max(thermal)),("closure",closure)):
                # Reconstructing a volume can differ by a few ulps.
                rounding=8*EPS*math.fsum(gross)/norm if field=="closure" else 0.
                assert math.isclose(it[field],value,rel_tol=32*EPS,abs_tol=rounding),(field,it[field],value)
            assert closure<=tol
            if max(relative,max(thermal))<=tol:
                final[serial]=(j,held)
                held=fresh
                records.append(dict(n=n,N=N,i=i,dt=dt,passes=j,work=work,
                         relative=relative,thermal=max(thermal),closure=closure,continuum=it["continuum"],
                         L=flux,applied=math.fsum(final[serial][1]),norm=norm,
                         peak=1+max(range(len(V)),key=lambda k:abs(fresh[k]))))
                break
            held=fresh
        else:
            raise AssertionError("Failed line coupling")
    assert all(next(stream,None) is None for stream in (power,iters,history))
    return final,records


def compare(ref,trial,a,b,sa,sb):
    ratio=len(b)//len(a)
    pairs=[(r,b[(r["i"]*ratio-1)*100+r["k"]-1]) for r in a]
    changes={}
    for key in ("T","pressure","h2","e","lw"):
        delta,k=max((abs(r[key]-s[key]),r["k"]) for r,s in pairs)
        changes[key]=delta
        changes[key+"_k"]=k
    return dict(n=a[0]["n"],reference=ref,trial=trial,**changes,
                work=sum(r["work"] for r in sb),
                line_erg=math.fsum(r["L"]*r["dt"] for r in sb),
                continuum_erg=math.fsum(r["continuum"]*r["dt"] for r in sb),
                line_gap=abs(math.fsum(r["L"]*r["dt"] for r in sa)/
                             math.fsum(r["L"]*r["dt"] for r in sb)-1) if sa else "")


def verify(series,path,control,out):
    data,cfg=timeline(series,254)
    _,rate=band(cfg["radiation"]["edges_ev"])
    out.mkdir()
    steps=[]
    comparisons=[]
    frames=[]
    for n in (254,260,292):
        runs={}
        for tag,(N,allowance) in CASES.items():
            folder=path/f"{tag}{n}"
            ref=control/f"{tag}{n}"
            for file in ("start.csv","bath.csv"):
                assert (folder/file).read_bytes()==(ref/file).read_bytes()
            first=[{k:v for k,v in s.items() if k!="pass"} for s in table(folder,"newton")
                   if s["i"]==s["pass"]==1]
            assert first==[s for s in table(ref,"newton") if s["i"]==1]
            held,reports=passes(folder,n,N,data,cfg,allowance)
            energies,profile=audit(folder,data,rate,allowance,held)
            _,prior=audit(ref,data,rate,allowance)
            runs[tag]=profile,reports
            source=table(folder,"power")
            for report in reports:
                i=report["i"]
                lo=(i-1)*100
                last=[r for r in source if r["i"]==i and r["pass"]==report["passes"]]
                frame=[]
                for k,line in enumerate(last):
                    a,b=profile[lo+k],prior[lo+k]
                    assert a["k"]==b["k"]==line["k"]==k+1
                    assert line["pressure"]==a["pressure"]
                    frame.append([k+1,data[n][0]["r"][k+1],line["outer"]-line["inner"],
                        line["outer"],a["T"],b["T"],a["T"]-b["T"],a["h2"],b["h2"],
                        a["h2"]-b["h2"],a["lw"],a["total"]])
                frames.append(dict(n=n,N=N,i=i,allowance=allowance,seconds=i*report["dt"],data=frame))
            comparisons.append(compare(tag+"-continuum",tag,prior,profile,None,reports))
            for i,(s,r) in enumerate(zip(energies,reports,strict=True)):
                assert math.isclose(s["surface"]/r["dt"]-r["applied"],r["continuum"],rel_tol=64*EPS)
                integrated=s["storage"]+r["dt"]*(r["continuum"]+r["L"])
                steps.append(dict(case=tag,**(s|r),
                     refreshed_gap=abs(integrated)/(r["dt"]*abs(r["L"])),
                     peak_T=profile[100*i+r["peak"]-1]["T"]))
        for ref,trial in (("one","weak"),("two","half"),("four","quarter"),("one","two"),("two","four")):
            a,sa=runs[ref]
            b,sb=runs[trial]
            comparisons.append(compare(ref,trial,a,b,sa,sb))
    save(out/"steps.csv",steps)
    save(out/"comparisons.csv",comparisons)
    precision=table(path,"levels")
    assert len(precision)==30
    for n in (254,260,292):
        base=path/f"one{n}"
        records=table(base,"power")[-100:]
        peak=max(range(100),key=lambda k:abs(records[k]["outer"]-records[k]["inner"]))+1
        for k in (1,22,32,peak,100):
            low,high=[r for r in precision if (r["k"],r["n"])==(k,n)]
            assert low["bits"]==144 and high["bits"]==224
            for r in (low,high):
                assert r["levels"]==63 and r["transitions"]==231 and r["peak"]==peak
                assert r["native_rad"]==records[k-1]["emission"]
                assert r["native_cont"]==records[k-1]["absorption"]
                assert r["native_coll"]==records[k-1]["collisional"]
                assert r["population_gap"]<=1e-12
                # The rate matrix uses 63 levels. Compare absolute
                # rounding error with gross traffic in both directions.
                assert r["power_defect"]<=math.sqrt(2.**(1-r["bits"]))*(r["gross_coll"]+r["gross_rad"])
                assert abs(r["coll"]-r["rad"])<=r["power_defect"]+math.ulp(r["rad"])
            assert low["rad"]==high["rad"]
    save(out/"levels.csv",precision)
    template=Path(__file__).with_name("ion_line_replay.html").read_text()
    content=json.dumps(frames,separators=(",",":"),allow_nan=False)
    (out/"replay.html").write_text(template.replace("/*DATA*/",content))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected SERIES TRIALS CONTINUUM NEW_OUT")
    verify(*map(Path,sys.argv[1:]))
