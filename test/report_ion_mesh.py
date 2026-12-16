"""Bracket a physical time on independent grids. Do not interpolate across shocks."""
import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path

from check_ion_clock import read_clock,save,source_data,verify
from check_ion_mesh import CASES,GRIDS,HARMONIC,LIMIT,check,lw_alone,subdivisions,table
from check_ion_paired import lw_blockers
from check_ion_radhydro import EPS
from report_ion_clock import integrated,ranking

def first_after(run,time):
    n=1
    while read_clock(run/f"step-{n}")["time"]<time:
        n+=1
    return n


def parent_values(rows,parts,*,graded=False):
    """Use exactly matching mass intervals. Face data use the original outer boundary."""
    m0=0.
    j=0
    for k in range(1,101):
        size=subdivisions(k,parts,graded)
        cells=rows[j:j+size]
        b=cells[-1]
        masses=[x["mass"]-y for x,y in zip(cells,[m0]+[x["mass"] for x in cells[:-1]])]
        m0=b["mass"]
        volumes=[m/r["rho"] for m,r in zip(masses,cells)]
        def mean(key,weights):
            return math.fsum(w*c[key] for w,c in zip(weights,cells))/math.fsum(weights)
        yield dict(k=k,mass=m0,r=b["r"],u=b["u"],pressure=mean("pressure",volumes),
                   rho=math.fsum(masses)/math.fsum(volumes),T=mean("T",masses),h2=mean("h2",masses))
        j+=size
    assert j==len(rows)


def check_failures(root):
    for name,parts in (("double",2),("quad",4)):
        for attempt in range(1,3 if parts==2 else 2):
            path=root/name/f"rejected-1-{attempt}"
            with (path/"failure.csv").open() as f:
                failure,=csv.DictReader(f)
            rows=table(path,"newton")
            assert not (path/"checkpoint").exists()
            assert failure["reason"]=="limit" and rows[-1]["row"]==10
            assert all(float(failure[k])==rows[-1][k] for k in ("dt","score","k","row","n"))
            assert len(rows)==65 and rows[-1]["iter"]==64
            yield dict(case=name,attempt=attempt,dt=rows[0]["dt"],row=rows[-1]["row"],
                       zone=rows[-1]["k"],initial=rows[0]["score"],final=rows[-1]["score"])


def bracket_rms(samples):
    """RMS for each of the four time pairs, with fixed reference scales."""
    values=[math.sqrt(math.fsum(d*d for d in col)/len(col))
            for col in zip(*samples,strict=True)]
    assert len(values)==4
    return dict(after=values[-1],smallest=min(values),largest=max(values))


def study(root,control,source,boundary,out,time,harmonic=None,t8=None,g8=None,m8=None,m4=None):
    _,cfg,_,_=source_data(source,boundary,260)
    tables=defaultdict(list)
    brackets={}
    tables["failures"].extend(check_failures(root))
    grids={"base":(control,1), **{name:(root/name,v[0]) for name,v in CASES.items()}}
    comparisons=[("base","flat"),("base","t2"),("flat","t2"),("t2","t4")]
    if harmonic is not None:
        grids.update({name:(harmonic/name,v[0]) for name,v in HARMONIC.items()})
        comparisons.extend([("t2","v2"),("t4","v4"),("v2","v4")])
    if t8 is not None:
        grids["t8"]=(t8,GRIDS["t8"][0])
        comparisons.append(("t4","t8"))
    for alternate,run in (("g8",g8),("m8",m8)):
        if run is None:
            continue
        if t8 is None:
            raise ValueError("Provide the original --t8 control for the comparison")
        grids[alternate]=(run,GRIDS[alternate][0])
        comparisons.append(("t8",alternate))
    if m4 is not None:
        grids["m4"]=(m4,GRIDS["m4"][0])
        comparisons.append(("t4","m4"))
        if m8 is not None:
            comparisons.append(("m4","m8"))
    failures={"double":(root/"double",2),"quad":(root/"quad",4)}
    for name,(run,parts) in {**grids,**failures}.items():
        accepted=name in grids
        start=table(run/("step-1" if accepted else "rejected-1-1"),"start")
        end=sum(subdivisions(k,parts,name=="g8") for k in range(1,26))
        temps=[r["T"] for r in start[:end]]
        jumps=[b-a for a,b in zip(temps,temps[1:]) if b>a]
        tables["initial"].append(dict(case=name,zones=len(start),inversions=len(jumps),
                                       largest=max(jumps,default=0.)))
        if not accepted:
            continue
        n=first_after(run,time)
        if name=="base":
            steps,rows,costs,rejected,target=verify(run,source,boundary,LIMIT,n)
        else:
            report,steps,rows,costs,rejected,target=check(run,name,control/"step-1",source,boundary,n)
            tables["remap"].extend(dict(case=name,**r) for r in report)
        assert len(steps)==n and 1<n and steps[-2]["time"]<time<=steps[-1]["time"]<=target
        zones=len(start)
        counts=list(ranking(run,costs,cfg["radiation"]["edges_ev"]))
        tables["ranking"].extend(dict(case=name,**r) for r in counts)
        alone=lw_alone(run,steps,costs)
        for rejection in rejected:
            sub=run/f"rejected-{rejection['step']}-{rejection['attempt']}"
            failed=lw_blockers(sub)
            tables["retries"].append(dict(case=name,**rejection,above_target=failed["above_target"],
                lw_alone=failed["lw_alone"]))
        heat=list(integrated(run,steps,rows,zones))
        tables["heating"].extend(dict(case=name,**r) for r in heat)
        brackets[name]=[]
        for s in steps[-2:]:
            t=s["step"]
            parents=list(parent_values(rows[(t-1)*zones:t*zones],parts,graded=name=="g8"))
            tables["bracket"].extend(dict(case=name,step=t,time=s["time"],**r) for r in parents)
            brackets[name].append(parents)
        result=dict(case=name,count=n,low=steps[-2]["time"],high=steps[-1]["time"],
            rejected=len(rejected),corrections=sum(c["corrections"] for c in costs),
            lw_largest=sum(c["largest"] for c in costs),lw_alone=alone,
            group2_last=sum(c["last"] for c in counts if c["group"]==2),
            last=sum(c["last"] for c in counts),velocity=steps[-1]["mass_velocity"],
            **{key:max(r[key] for r in heat if r[key] is not None)
               for key in ("forward","cool","lw_step_pv","lw_cool_pv")},
            **{key:max(abs(s[key]) for s in steps)
               for key in ("whole","energy","group","momentum","closure","absorption_cool")})
        tables["summary"].append(result)
        print(name,n,result["corrections"],result["lw_largest"],alone,flush=True)
    for l,r in comparisons:
        for key in ("pressure","rho","T","h2","u","r"):
            relative=key in ("pressure","rho","r")
            pairs=[]
            common=[]
            for a,b,c,d in zip(*brackets[l],*brackets[r],strict=True):
                assert all(math.isclose(z["mass"],a["mass"],rel_tol=64*EPS) for z in (b,c,d))
                scale=d[key] if relative else 1.
                distances=[abs(x[key]-y[key])/scale for x in (a,b) for y in (c,d)]
                if 10<=d["k"]<=25:
                    common.append(distances)
                pairs.append(dict(left=l,right=r,key=key,relative=relative,k=d["k"],mass=d["mass"],
                    after=distances[-1],smallest=min(distances),largest=max(distances)))
            tables["comparison"].append(max(pairs,key=lambda x:x["after"]))
            if harmonic is not None or t8 is not None:
                # Use the same original faces as the common-duration test.
                # Measure sampling sensitivity by trying all four pairs
                # of the two retained samples, without interpolating states.
                assert len(common)==16
                tables["rms"].append(dict(left=l,right=r,key=key,relative=relative,
                                          **bracket_rms(common)))
    out.mkdir()
    for key,rows in tables.items():
        save(out/(key+".csv"),rows)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("root","control","source","boundary","out"):
        parser.add_argument(arg,type=Path)
    parser.add_argument("time",type=float)
    parser.add_argument("harmonic",nargs="?",type=Path)
    parser.add_argument("--t8",type=Path,help="205-shell minmod run directory")
    parser.add_argument("--g8",type=Path,help="209-shell graded minmod run directory")
    parser.add_argument("--m8",type=Path,help="205-shell run with reconstructed neutral H and H2")
    parser.add_argument("--m4",type=Path,help="145-shell run with reconstructed neutral H and H2")
    study(**vars(parser.parse_args()))
