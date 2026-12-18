"""Validate the static angular benchmark and coupled Run 100 replays."""
from decimal import Decimal, localcontext
from itertools import product, pairwise
from math import fsum, ulp
from pathlib import Path
import sys

from check_accretion_refinement import internal_flux, controller
from check_growth_window import trajectory
from check_hot_background import A_RAD, fluxes
from check_radiation_trace import GAMMA, C2, B
from cloud_common_time import clock, history
from cloud_ledger_balance import rows, consistent
from cloud_prefix import pinned_provenance
from cloud_ray_balance import balance, history as rays
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, checkpoint_config, differences
from compare_projection_window import records, save, summary
from ir_static_reference import analytic, boundary_response, reference


def annuli(r,p):
    """Independent half volumes from differences of sphere-cylinder intersections."""
    R = list(map(Decimal,r))
    groups = [[] for _ in r[1:]]
    idx = 0
    for i,(a,b) in enumerate(pairwise(R)):
        edges = [b*b-(b*b-a*a)*(Decimal(p-m)/p)**2 for m in range(p+1)]
        for left,right in pairwise(edges):
            def piece(radius):
                x,y = max(Decimal(0),radius**2-left),max(Decimal(0),radius**2-right)
                return x*x.sqrt()-y*y.sqrt()
            for k in range(i,len(groups)):
                u,v = R[k:k+2]
                weight = (piece(v)-piece(u))/(2*(v**3-u**3))
                check(weight>0,"Unresolved chord")
                groups[k].append((idx,weight))
                idx += 1
    return groups


def angular_state(path,grid,state,bath,p,original=None):
    n = len(grid)
    stored = rays(path,n,segments=n*(n+1)//2*p)
    info = balance(bath,grid,stored,state["E_1"],state["ir_lo"])
    peak = Decimal(0)
    if original is not None:
        coarse,base = original
        for k,shell in enumerate(coarse):
            for i,(index,weight) in enumerate(shell):
                for d in range(2):
                    current = sum(w*(bath+stored[d][j]+stored[d+2][j])
                                  for j,w in grid[k][p*i:p*i+p])/weight
                    initial = bath+base[d][index]+base[d+2][index]
                    peak = max(peak,abs(current-initial)/initial)
        # Float64 geometry in the split relative to exact cylinder weights.
        check(peak<=32*p*Decimal(ulp(1.)),"Changed original directional mean")
    return dict(peak_initial=float(peak),**info)


def benchmark(data,s,out):
    material = list(rows(data/"medium.csv"))
    check(len(material)==101,"Missing shells")
    for i,x in enumerate(material):
        check(x["k"]==i+1 and x["bath"]==A_RAD*54.5**4 and x["chi"]>0 and x["km"]>0
              and all(x[key]==s[field][i+offset] for key,field,offset in
                      (("r","r",1),("T","T",0),("rho","rho",0),("energy","E_1",0),
                       ("comoving","F_1",1),("u","u",1))), "Changed material")
    save(out/"uniform.csv",analytic())
    ref = list(reference(material))
    save(out/"reference.csv",ref)
    incoming = []
    values = {(v["order"],v["face"]):v["flux"] for v in ref}
    for v in boundary_response(material):
        key = (v["order"],v["face"])
        a,b = v["incident_only"],v["fixed_sources"]
        total = values[key]
        gap = fsum((a,b,-total))
        # Relative cancellation can be arbitrarily strong. Use a flux
        # scale before subtraction for the linearity check.
        if 30<=key[1]<=37 or key[1]==102:
            check(a<=0<b and abs(gap)<=len(material)*ulp(max(abs(a),b)),
                  "Illumination and fixed emissivity did not superpose")
        incoming.append(dict(**v,net=total,gap=gap))
    save(out/"illumination.csv",incoming)
    exact = {a["face"]:a["flux"] for a in ref if a["order"]==128}
    table = list(records(data/"static.csv"))
    layout = list(product((1,2,4,8),(1,2,4,8,16),("direct","control","joint")))
    check(len(table)==len(layout)*len(material),"Missing static sweep")
    point,summary_rows = [],[]
    for i,(b,p,method) in enumerate(layout):
        trial = table[i*101:(i+1)*101]
        # One rounding unit per direction in the longest angular sum.
        bound = (101+11*(b-1))*p*ulp(1.)
        check(all(0<=float(trial[0][key])<=bound for key in ("budget","residual")),
              "Static shell balance or moment residual")
        for j,v in enumerate(trial,2):
            check((int(v["bins"]),int(v["rings"]),v["method"],int(v["face"]))==(b,p,method,j)
                  and float(v["r_cm"])==s["r"][j-1] and float(v["low"])>0
                  and (b!=1 or float(v["weight"])==material[j-2]["weight"]),
                  "Changed radius, method, angular weight or positivity")
        region = []
        for j in range(30,38):
            v = trial[j-2]
            value = float(v["flux"])
            region.append(dict(bins=b,rings=p,method=method,face=j,weight=v["weight"],
                               flux=value,reference=exact[j],delta=value-exact[j],
                               relative=(value-exact[j])/exact[j]))
        point.extend(region)
        peak = max(region,key=lambda v:abs(v["relative"]))
        summary_rows.append(dict(bins=b,rings=p,method=method,relative33=region[3]["relative"],
                                 face=peak["face"],peak=peak["relative"],
                                 **{k:trial[0][k] for k in ("iteration","change","budget","residual","low")}))
    save(out/"transition.csv",point)
    save(out/"static_errors.csv",summary_rows)


def profile_changes(first,second,a,b,dt):
    for key in ("T","rho","x_chem_1","x_chem_2","u","F_1","E_1","E_3","h2_pops"):
        low = None
        if key=="rho":
            low = a["rho_lo"],b["rho_lo"]
        elif key.startswith("E_"):
            offset = int(key[2:])-1
            low = a["radiation_lo"][offset::6],b["radiation_lo"][offset::6]
        yield dict(first=first,second=second,**differences(dt,key,a[key],b[key],low))


def audit(root,control,data,out):
    start = 1021
    source = checkpoint(root,start)
    pinned_provenance(root,root/"pin/prefix.sha256",range(start,start+2))
    states,costs = history(root/"pin")
    prev,end = states[start:start+2]
    dt = float(end["dt_s"])
    header,t,s = read(source,precise=True)
    settings = checkpoint_config(header)
    check(clock(prev)==t and settings["radiation"].pop("ir_rings",1)==1 and
          settings["radiation"]["ngroups"]==6,"Unexpected config")
    out.mkdir()
    benchmark(data,s,out)
    grids = {p:annuli(s["r"],p) for p in (1,2,4)}
    original = grids[1],rays(source,101)
    bath = Decimal(A_RAD*54.5**4)
    work,angular,flux,changes,errors = [],[],[],[],[]
    profiles = {}
    for name in ("1","2-shaped","4-shaped","2-flat","4-flat"):
        p = int(name[0])
        if p==1:
            folder = control/"1"
            initial,last = source,checkpoint(root,start+1)
            step = next(records(folder/"sequence.csv"))
            cost = next(records(folder/"cost.csv"))
            rad = next(records(folder/"radiation.csv"))
            check(int(step["step"])==int(cost["step"])==int(rad["step"])==start+1 and
                  float(step["dt_s"])==dt and clock(step)==clock(end) and
                  float(step["err_est"])==float(costs[start]["error_estimate"]),"Missing control")
            steps = [dict(step,wall_s=cost["wall_s"],absolute_erg=rad["absolute_erg"],mode="trbdf2")]
            surface = [v for v in rows(control/"surface.csv") if v["parts"]==v["seq"]==1]
            faces = [v for v in rows(control/"faces.csv") if v["parts"]==v["seq"]==1]
        else:
            folder = data/name
            initial = folder/"initial.h5"
            h,epoch,initial_state = read(initial,precise=True)
            cfg = checkpoint_config(h)
            check(cfg["radiation"].pop("ir_rings")==p and cfg==settings and
                  epoch==t and initial_state==s,"Changed initial trajectory")
            steps,last = trajectory(root,folder,start,prev,[end],anchor=initial,targets=[clock(end)])
            surface = fluxes(folder/"surface.csv",[p],dict(radius_cm=s["r"][-1]),counts={p:len(steps)})
            faces = list(rows(folder/"faces.csv"))
        angular.append(dict(name=name,seq=0,**angular_state(initial,grids[p],s,bath,p,original)))
        check(len(surface)==2*len(steps) and len(faces)==100*len(surface),"Missing flux sample")
        peaks = list(records(folder/"peaks.csv"))
        if p==1:
            peaks = [v for v in peaks if int(v["step"])==start+1]
        check(len(peaks)==13*len(steps),"Unexpected number of time error estimates")
        before = s
        for i,z in enumerate(steps,1):
            k=start+i
            _,_,tr = read(folder/f"tr-{k}.h5",precise=True)
            path = folder/f"trial-{k}.h5"
            _,stamp,after = read(path,precise=True)
            check(stamp==clock(z),"Wrong endpoint")
            errors.append(dict(name=name,**controller(p,z,peaks[13*(i-1):13*i],
                               (before,tr,after),settings["solver"]["dterr_rtol"])))
            angular.append(dict(name=name,seq=i,**angular_state(path,grids[p],after,bath,p)))
            for h,f in enumerate((GAMMA*(1+B),C2)):
                j = (i-1)*2+h
                stage = surface[j]
                consistent(stage["seconds"],f*float(z["dt_s"]),float(z["dt_s"]),3)
                for face,x in enumerate(faces[100*j:100*(j+1)],2):
                    F = after["F_1"][face-1] if h else (before["F_1"][face-1]+tr["F_1"][face-1])/2
                    check(x["face"]==face and x["r"]==s["r"][face-1] and x["comoving"]==F and
                          all(x[key]==stage[key] for key in ("parts","seq","theta")),"Stage mismatch")
            before = after
        check(read(last,precise=True)[2]==after,"Unexpected final profile")
        profiles[name] = after
        integrated = list(internal_flux(p,surface,faces,dt))
        flux.extend(dict(name=name,**z) for z in integrated)
        times = list(records(folder/"cost.csv"))[:len(steps)]
        work.append(dict(**summary(name,steps),newton=sum(int(s["accepted_newton"]) for s in steps),
                         compile_s=fsum(float(a["compile_s"]) for a in times),
                         peak_rss=max(int(a["peak_rss_bytes"]) for a in times),
                         mean33=integrated[31]["net"],mean34=integrated[32]["net"],
                         surface=fsum(a["seconds"]*a["net"] for a in surface)/dt))
    for a,b in (("1","2-shaped"),("2-shaped","4-shaped"),("1","4-shaped"),
                ("2-flat","2-shaped"),("4-flat","4-shaped"),("1","2-flat"),("2-flat","4-flat")):
        changes.extend(profile_changes(a,b,profiles[a],profiles[b],dt))
    for key,table in (("work",work),("angular",angular),("flux",flux),("fields",changes),
                      ("controller",errors)):
        save(out/(key+".csv"),table)


if __name__=="__main__":
    check(__debug__ and len(sys.argv)==5,"Supply ROOT CONTROL TRIALS NEW_OUTPUT with assertions enabled")
    with localcontext() as ctx:
        ctx.prec=90
        audit(*map(Path,sys.argv[1:]))
