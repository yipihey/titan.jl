"""Independent time, chemistry, inventory and energy checks on the initial cloud."""
from collections import Counter
import math
from pathlib import Path
import sys
import tomllib

from check_ion_clock import controls, verify_history
from check_ion_origin import original, conditional, digest, save, table
from check_ion_origin_refine import END, schedule, surface
from check_ion_radhydro import budget, EPS, records

MOTION="fe243322e7db00eb50afe34f9ca666f06442a1839072da339cc5677c1ec9abea"


def chemical_controls(old,new,mass,hydro):
    rapid,largest=controls(old,new,mass,hydro)
    for k,(a,b) in enumerate(zip(old,new,strict=True),1):
        for key,kind in (("ne","electrons"),("nH2","molecules"),("nHD","hd")):
            x,y=a[key]/a["rho"],b[key]/b["rho"]
            change=abs(y-x)/a["D"] if key=="nHD" else abs(math.log(y/x))
            if change>largest[0]:
                largest=change,kind,k
    return rapid,largest


def chemistry(s):
    return dict(e=s["e"],h2=s["h2"],hd=s["nHD"]/s["rho"]/s["D"],
                dp=s["nDp"]/s["rho"]/s["D"],T=s["T"],rho=s["rho"],
                u=s["u"],pressure=s["pressure"],hm=s["hm"],mp=s["mp"])


def charge_terms(row,s,k,a,b):
    assert (row["n"],row["k"],row["dt"])==(s["step"],k,s["dt"])
    assert min(row["gain"],row["loss"])>=0
    gross=row["gain"]+row["loss"]
    assert abs(math.fsum((row["gain"],-row["loss"],-row["H"])))<=8*EPS*gross
    terms=("H","D","He","ions","minus")
    error=math.fsum([row["delta"]]+[-row[key] for key in terms])
    norm=sum(abs(row[key]) for key in terms)+abs(row["delta"])
    assert abs(error-row["closure"])<=8*EPS*norm and abs(row["closure"])<=row["bound"]
    # The independent inventory divides by the summed nuclei in each
    # state. Allow both 64-ulp inventory errors and the divisions.
    assert abs(math.fsum((b["e"],-a["e"],-row["delta"])))<=136*EPS*(a["e"]+b["e"])
    return {key:row[key] for key in (*terms,"delta","gain","loss","closure")}


def verify_run(base,run,name,parts,cap,reference,*,end=END,observe=None):
    assert end==END or (not parts and END<end<math.inf)
    initial,cfg,halo,rate,dt=original(base/"initial")
    start=table(base/"first/balanced-1","start")
    assert table(run/"step-1","start")==start
    bath=table(run/"step-1","bath")[0]["E"]
    expected=tomllib.loads((reference/"step-1/checkpoint/latest.toml").read_text())["contract"]
    if name!="ir8":
        expected["solver"]["scripts/ion_motion.jl"]=MOTION
    if parts:
        expected["refinement"]["parts"]=parts
        targets=list(schedule(parts))
        measure=controls
    else:
        del expected["refinement"]
        del expected["driver"]["ion_origin_refine"]
        expected["driver"]["ion_chemical_clock"]=digest(Path("test/ion_chemical_clock.jl"))
        expected["limit"]=cap
        targets=(dt,END) if end==END else (dt,END,end)
        measure=chemical_controls
    actual=tomllib.loads((run/"step-1/checkpoint/latest.toml").read_text())["contract"]
    assert actual==expected
    allowance=expected["allowance"]
    peak_fields=[]
    totals=[Counter() for x in start]
    sources=records(run.parent/(name+"-src"),"electron") if not parts else None
    endpoint=[]
    def capture(s,old,new,mass,halo,rows):
        path=run/f"step-{s['step']}"
        groups={(g["k"],g["g"]):g for g in table(path,"groups")}
        surface(path,groups[len(new),1],old,new,mass,bath,True)
        used=budget(path,rate,allowance,len(new))
        if observe is not None:
            observe(path,s,old,new,mass,groups,rows,used)
        for r in used:
            if r["iteration"]==s["passes"]:
                totals[r["k"]-1]["defect"]+=r["exposure"]
                totals[r["k"]-1]["thermal"]+=r["thermal"]
        changes=[]
        for k,(x,y,row,v) in enumerate(zip(old,new,rows,totals,strict=True),1):
            a,b=chemistry(x),chemistry(y)
            if sources is not None:
                v.update(charge_terms(next(sources),s,k,a,b))
            delta=abs(math.log(b["e"]/a["e"]))
            # If x' = -K x^2 with K frozen at the net rate fitted to this
            # interval, BE underestimates the increase in reciprocal x by
            # (x_old-x_new)^2 / (x_old*x_new^2). Never feed this estimate
            # back into the state. Test it against temporal refinement.
            v["inverse"]+=((a["e"]-b["e"])/b["e"])**2/a["e"]
            v["forward"]+=row["forward"]
            v["max_e"]=max(v["max_e"],delta)
            v["max_h2"]=max(v["max_h2"],abs(math.log(b["h2"]/a["h2"])))
            v["max_hd"]=max(v["max_hd"],abs(b["hd"]-a["hd"]))
            if s["time"]==end and s["time_lo"]==0:
                endpoint.append(dict(**b,r=y["r"],mass=row["mass"],
                                     lw=groups[k,3]["E"],ir=groups[k,1]["E"]))
            changes.append(delta)
        peak_fields.append(dict(run=name,step=s["step"],dt=s["dt"],time=s["time"],lo=s["time_lo"],
            work=s["work"],peak=s["change"],kind=s["criterion"],zone=s["zone"],
            e=new[0]["e"],h2=new[0]["h2"],hd=chemistry(new[0])["hd"],T=new[0]["T"],
            max_e=max(changes),whole=s["whole"],L=s["L"],applied=s["applied"]))
    steps,_,_,failed,target=verify_history(run,None,initial,cfg,halo,rate,expected,conditional(start),
                                          capture,targets=targets,measure=measure)
    assert not failed and len(endpoint)==len(start) and target==end
    assert sources is None or next(sources,None) is None
    def peak(key):
        return max(v[key] for v in totals)
    shells=[dict(run=name,k=k,**b,proxy=b["e"]*v["inverse"],forward=v["forward"],
                 defect=v["defect"],thermal=v["thermal"])
            for k,(b,v) in enumerate(zip(endpoint,totals,strict=True),1)]
    result=dict(run=name,limit=expected["limit"],steps=len(steps),work=sum(s["work"] for s in steps),
        dt_max=max(s["dt"] for s in steps),dt_weighted=math.fsum(s["dt"]**2 for s in steps)/end,
        electron_steps=sum(s["criterion"]=="electrons" for s in steps),
        max_e=peak("max_e"),max_h2=peak("max_h2"),max_hd=peak("max_hd"),
        e=endpoint[0]["e"],h2=endpoint[0]["h2"],T=endpoint[0]["T"],proxy=shells[0]["proxy"],
        escaped=math.fsum(s["L"]*s["dt"] for s in steps),applied=math.fsum(s["applied"]*s["dt"] for s in steps),
        whole=max(abs(s["whole"]) for s in steps),defect=peak("defect"),forward=peak("forward"))
    print(name,len(steps),result["e"],result["proxy"],flush=True)
    integrals=[] if parts else [dict(run=name,k=k,**{key:v[key] for key in
        ("delta","H","gain","loss","D","He","ions","minus","closure")}) for k,v in enumerate(totals,1)]
    return result,peak_fields,shells,endpoint,integrals


def compare(profiles,left,right):
    rows=[]
    for field in profiles[left][0]:
        a=[r[field] for r in profiles[left]]
        b=[r[field] for r in profiles[right]]
        diff=[x-y for x,y in zip(a,b,strict=True)]
        k=max(range(len(diff)),key=lambda i:abs(diff[i]))
        scale=max(map(abs,b))
        rows.append(dict(left=left,right=right,field=field,k=k+1,signed=diff[k],
                         scale=scale,relative=abs(diff[k])/scale))
    return rows


def check(parent,runs,out,names):
    ref=parent/"ir8"
    history=[]
    shells=[]
    results={}
    profiles={}
    sources=[]
    for name in names:
        parts=int(name[1:]) if name.startswith("n") else 8 if name=="ir8" else 0
        cap=None if parts else int(name[1:])/1000
        path=ref if name=="ir8" else runs/name
        s,h,p,b,terms=verify_run(parent/"base",path,name,parts,cap,ref)
        sources.extend(terms)
        results[name]=s
        profiles[name]=b
        history.extend(h)
        shells.extend(p)
    # Only the endpoint is synchronized across all schedules. Compare
    # the first-order extrapolation from successive nested schedules
    # with both the adaptive states and their independent rate estimates.
    def estimate(coarse,fine):
        return 2*results[fine]["e"]-results[coarse]["e"]
    older=estimate("ir8","n16")
    reference=estimate("n16","n32")
    for s in results.values():
        s.update(reference=reference,shift=abs(reference-older)/reference,
                 relative=s["e"]/reference-1)
    differences=[]
    for left,right in (("ir8","n16"),("n16","n32"),("c20","c10"),("c10","c5"),("n32","c5")):
        if left in profiles and right in profiles:
            differences.extend(compare(profiles,left,right))
    out.mkdir()
    for name,rows in (("summary",list(results.values())),("history",history),
                      ("shells",shells),("differences",differences),("sources",sources)):
        save(out/f"{name}.csv",rows)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected REFINEMENT_REPLAY CLOUD_RUNS NEW_OUT with assertions enabled")
    check(*map(Path,sys.argv[1:]),("ir8","n16","n32","c20","c10","c5"))
