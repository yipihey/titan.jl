"""Compare matched Run 100 IR histories and conservative face powers."""
from decimal import localcontext
from math import fsum, pi
from pathlib import Path
import sys

from check_accretion_refinement import PARTS, START, END, report
from check_hot_background import C
from check_interface_paths import weights, initial_layout, inspect
from cloud_ledger_balance import rows, consistent
from cloud_common_time import clock
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import records, save
from subprocess import run


def fields(root,control,joint):
    source = checkpoint(root,START)
    grid = weights(read(source)[2]["r"])
    spans,bath,_ = initial_layout(source,joint,1,grid)
    energy,diff = [],[]
    for p in PARTS:
        times = {}
        for method,folder in (("control",control),("joint",joint)):
            samples = {}
            for i,z in enumerate(records(folder/str(p)/"sequence.csv"),1):
                path = folder/str(p)/f"trial-{START+i}.h5"
                sample = inspect(path,grid,spans,bath)
                check(sample["min_I_B"]>0,"Nonpositive stored angular mean")
                energy.append(dict(method=method,parts=p,seq=i,**sample))
                samples[clock(z)] = path
            times[method] = samples
        for i,(stamp,a) in enumerate(times["control"].items(),1):
            b = times["joint"][stamp]
            ca,ta,x = read(a,precise=True)
            cb,tb,y = read(b,precise=True)
            check(ca==cb and ta==tb==stamp and x["r"]==y["r"],"Different endpoint")
            for key in ("T","rho","x_chem_1","x_chem_2","u","E_1","F_1"):
                delta = [v-u for u,v in zip(x[key],y[key],strict=True)]
                j = max(range(len(delta)),key=lambda k:abs(delta[k]))
                diff.append(dict(parts=p,seq=i,field=key,index=j+1,control=x[key][j],
                                 joint=y[key][j],change=delta[j]))
    return energy,diff


def integrated(folder,p):
    surfaces = [r for r in rows(folder/"surface.csv") if r["parts"]==p]
    faces = [r for r in rows(folder/"faces.csv") if r["parts"]==p]
    steps = list(records(folder/str(p)/"sequence.csv"))
    for k in range(END-START):
        indices = [i for i,r in enumerate(steps) if k*p<int(r["goal"])<=(k+1)*p]
        start,stop = 2*indices[0],2*(indices[-1]+1)
        stages = surfaces[start:stop]
        dt = fsum(q["seconds"] for q in stages)
        for j in range(100):
            column = faces[100*start+j:100*stop:100]
            def mean(key):
                return fsum(q["seconds"]*z[key] for q,z in zip(stages,column,strict=True))/dt
            yield dict(endpoint=START+k+1,face=j+2,dt_s=dt,
                       comoving=mean("comoving"),net=mean("net"),net_erg=mean("net")*dt*4*pi*column[0]["r"]**2)


def differences(first,last,method,a,b):
    for field in ("comoving","net","net_erg"):
        for k in [*range(START+1,END+1),0]:
            left,right = ([v for v in data if v.get("endpoint",0)==k] for data in (first,last))
            check(len(left)==len(right)==100 and all(x["face"]==y["face"] for x,y in zip(left,right)),
                  "Missing flux comparison")
            delta = [y[field]-x[field] for x,y in zip(left,right)]
            j = max(range(len(delta)),key=lambda i:abs(delta[i]))
            yield dict(comparison=method,a=a,b=b,endpoint=k,field=field,face=j+2,
                       first=left[j][field],second=right[j][field],delta=delta[j],delta33=delta[31])


def verify_beams(joint):
    stages = list(rows(joint/"surface.csv"))
    beams = list(rows(joint/"beams.csv"))
    flux = list(rows(joint/"faces.csv"))
    for i,(z,b) in enumerate(zip(stages,beams,strict=True)):
        x = flux[100*i+31]
        check(all(z[key]==b[key]==x[key] for key in ("parts","seq","theta")) and x["face"]==33,
              "Misplaced beam sample")
        # The raw prediction excludes the jump. One projected disk
        # covers a quarter of the full sphere, so delta F = c b / 4.
        corrected = x["angular"]+C*b["jump33"]/4
        consistent(corrected,b["direct33"],abs(corrected)+abs(b["direct33"]),101)
        check(min(b["minimum_mean"],b["minimum_exit"],b["incoming"])>0,
              "Nonpositive ray on an accepted stage")
        yield dict(**b,corrected33=corrected,net33=x["net"],residual33=x["net"]-corrected)


def compare(root,control,joint,out):
    out.mkdir()
    report(root,control,out/"control")
    report(root,joint,out/"joint",joint=True)
    final = f"trial-{START+2*(END-START)}.h5"
    run(["h5diff","-q",joint/"2"/final,joint/"2/restart"/final],check=True)
    save(out/"beams.csv",verify_beams(joint))
    builds,work,comparison = [],[],[]
    for p in PARTS:
        factors = list(rows(joint/str(p)/"factors.csv"))
        check(factors and all(z["columns"]==101+z["active"] and z["nonzero"]>0 and
              2<=z["first"]<=z["last"]<=101 and z["theta"] in (.5,1.) for z in factors),
              "Inconsistent IR factor")
        builds.extend(dict(parts=p,**r) for r in factors)
    flux = {}
    for method,folder in (("control",control),("joint",joint)):
        costs = list(rows(out/method/"totals.csv"))
        ledger = list(rows(out/method/"energy.csv"))
        for p,z,e in zip(PARTS,costs,ledger,strict=True):
            check(p==z["parts"]==e["parts"],"Schedule mismatch")
            work.append(dict(method=method,parts=p,steps=z["steps"],newton=z["newton"],
                             gmres=z["gmres"],transfers=z["transfers"],net_s=z["wall_s"]-z["compile_s"],
                             peak_rss=z["peak_rss_bytes"],signed=e["original"],absolute=e["original_abs"],
                             wide_absolute=e["wide_abs"],mass20=z["mass20_msun"],escaped=z["H2_escape_erg"]))
            full = [r for r in rows(out/method/"faces.csv") if r["parts"]==p]
            flux[method,p] = full+list(integrated(folder,p))
            if p>1:
                comparison.extend(differences(flux[method,p//2],flux[method,p],method,p//2,p))
    for p in PARTS:
        comparison.extend(differences(flux["control",p],flux["joint",p],"switch",p,p))
    angular,profiles = fields(root,control,joint)
    for name,table in (("work",work),("builds",builds),("flux",comparison),
                       ("angular",angular),("profiles",profiles)):
        save(out/(name+".csv"),table)


if __name__=="__main__":
    check(__debug__ and len(sys.argv)==5,"Use assertions and supply ROOT CONTROL JOINT NEW_OUTPUT")
    with localcontext() as context:
        context.prec = 90
        compare(*map(Path,sys.argv[1:]))
