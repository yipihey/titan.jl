"""Reconcile the integrated shell 32 H2 equation with independent trial checkpoints.

Pass --initial RUN to extract compact endpoints. Use --saved CSV to repeat
the budget from those endpoints and the original stage tables.
"""
import argparse
from math import fsum, isfinite, pi
from pathlib import Path

from check_graded_retry import clock, compare
from check_lw_rows import B
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, shell_volume
from compare_projection_window import save
from material_transport import reconstruct
from verification_csv import rows


def mass_rates(s):
    """Compare both reconstructions at both boundaries of a fixed shell."""
    r=[float(s[f"r{j}"]) for j in range(30,36)]
    check(all(0<a<b for a,b in zip(r,r[1:])),"Unordered face radii")
    c=[0.5*(a+b) for a,b in zip(r,r[1:])]
    rho=[float(s[f"rho{j}"]) for j in range(30,35)]
    check(all(0<x<float("inf") for x in rho),"Invalid density")
    check(rho[2]*shell_volume(r[2],r[3])==float(s["mass_g"]),"Inconsistent shell mass")
    rates={}
    for j,side in enumerate(("inner","outer")):
        u=float(s[f"u{j+32}"])
        site=dict(u=u,r=r[j+2])
        for k in range(4):
            site[f"c{k}"]=c[j+k]
            site[f"q{k}"]=rho[j+k]
        original,graded=reconstruct(site)
        area_speed=4*pi*site["r"]**2*u
        rates[side+"_original"]=area_speed*float(original)
        rates[side+"_graded"]=area_speed*float(graded)
    for key in ("original","graded"):
        rates["net_"+key]=rates["inner_"+key]-rates["outer_"+key]
    return rates


def terms(audit,m0,x0,m1,x1):
    """Split M1(x1-x0) using the original mass-weighted abundance equation."""
    def total(key):
        return fsum(float(r[key])*float(r["h"])*(1+B if r["stage"]=="midpoint" else 1)
                    for r in audit)
    # The advective term includes any mass-equation error. The archived
    # trial did not record an independent mass residual at each stage.
    adv=fsum((total("adv"),-x0*(m1-m0)))/m1
    mix,chem,res=(total(key)/m1 for key in ("mix","chem","res"))
    return dict(change=x1-x0,advection_minus_bulk=adv,mixing=mix,chemistry=chem,
                residual=res,storage_gap=fsum((m1*x1,-m0*x0,-total("storage")))/m1,
                remainder=fsum((x1,-x0,-adv,-mix,-chem,-res)))


def extract(initial,raw,runs):
    i=31
    cfg,t,x=read(checkpoint(initial,2332),precise=True)
    volume=shell_volume(x["r"][i],x["r"][i+1])
    def summary(name,t,state):
        # Julia indices for the union of the two four-cell stencils.
        stencil={f"{key}{j}":state[key][j-1] for key,indices in
                 (("r",range(30,36)),("rho",range(30,35)),("u",(32,33))) for j in indices}
        return dict(name=name,time_s=t[0],time_lo_s=t[1],mass_g=volume*state["rho"][i],
                    fraction=state["x_chem_2"][i],T=state["T"][i],hd=state["x_chem_6"][i],**stencil)
    yield summary("start",t,x)
    for name,(last,_) in runs.items():
        path=raw/name/f"trial-{int(last['step'])}.h5"
        config,t,state=read(path,precise=True)
        check(config==cfg and state["r"]==x["r"],"Changed configuration or grid")
        yield summary(name,t,state)


def inventory(raw,ref,out,counts,*,initial=None,saved=None):
    diag=rows(ref/"diagnostics.csv")
    check([float(d["step"]) for d in diag]==list(range(2332,2337)),"Wrong interval")
    runs={}
    for n in counts:
        name=f"n{n}" if n else "adaptive"
        check(name not in runs,"Repeated trajectory")
        _,points=compare(raw,n,diag)
        runs[name]=points[2336],rows(raw/name/"audit.csv")
    if initial:
        snapshots=list(extract(initial,raw,runs))
    else:
        snapshots=rows(saved)
    check([s["name"] for s in snapshots]==["start",*runs],"Mismatched endpoint list")
    for i,s in enumerate(snapshots):
        check(clock(s)==clock(diag[-1 if i else 0]),"Unmatched clock")
        check(0<float(s["mass_g"])<float("inf") and 0<=float(s["fraction"])<=1,
              "Invalid endpoint mass or abundance")
    start=snapshots[0]
    rates=[dict(name=s["name"],**mass_rates(s)) for s in snapshots]
    m0,x0=float(start["mass_g"]),float(start["fraction"])
    result=[]
    for s in snapshots[1:]:
        name=s["name"]
        end,audit=runs[name]
        check(all(float(s[k])==float(end[k]) for k in ("T","fraction","hd")),
              "Stage does not match saved shell")
        m1,x1=float(s["mass_g"]),float(s["fraction"])
        budget=terms(audit,m0,x0,m1,x1)
        check(all(map(isfinite,budget.values())),"Nonfinite budget")
        result.append(dict(name=name,T=s["T"],mass_change=m1/m0-1,**budget))
    out.mkdir()
    save(out/"endpoints.csv",snapshots)
    save(out/"rates.csv",rates)
    save(out/"inventory.csv",result)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("raw","ref","out"):
        p.add_argument(k,type=Path)
    p.add_argument("counts",type=int,nargs="+",choices=(0,1,2,4))
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--initial",type=Path)
    mode.add_argument("--saved",type=Path)
    inventory(**vars(p.parse_args()))
