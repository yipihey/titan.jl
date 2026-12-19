"""Audit the Run 104 hydrogen inventory and the first nonphysical step."""
from math import fsum, isclose, ulp
from pathlib import Path
import sys

from cloud_spectrum import check
from compare_projection_window import save
from verification_csv import records


def read(folder,name):
    return list(records(folder/(name+".csv")))


def inventory(rows):
    first=None
    worst=None
    for step,r in enumerate(rows):
        check(int(r["step"])==step,"Noncontiguous inventory")
        free=1-float(r["hp"])-float(r["h2"])-float(r["doh"])*float(r["hd"])
        check(free==float(r["free"]) and (free<0)==(int(r["negative"])>0)
              and (free<0)==(float(r["excess_g"])>0),"Inconsistent hydrogen count")
        if free<0 and first is None:
            first=step
        if worst is None or free<float(worst["free"]):
            worst=r
    return first,worst


def transport(row):
    r={k:float(v) for k,v in row.items()}
    x=r["fraction"]
    x0=r["previous_fraction"]
    inner,outer=r["inner"],r["outer"]
    mass,h=r["mass"],r["dt"]
    adv=inner*r["left"]-outer*r["right"]
    mix=-r["mix_left"]*(x-r["xm"])+r["mix_right"]*(r["xp"]-x)
    chem=fsum(r[k] for k in ("hm","ion","neutral","electron","lw","hd"))*2*mass/r["nHtot"]
    check(adv==r["advection"] and mix==r["mixing"] and isclose(chem,r["chemistry"],rel_tol=2e-14),
          "Transport or chemistry mismatch")
    residual=(mass*x-r["previous_mass"]*x0)/h-adv-mix-r["chemistry"]
    check(residual==r["residual"],"Wrong H2 residual")
    # Subtract advection of a uniform upstream field x0. Retain the
    # small continuity defect so the specific fraction budget closes.
    scale=h/mass
    mass_error=(mass-r["previous_mass"])/h-(inner-outer)
    terms=dict(adv=scale*(inner*(r["left"]-x0)-outer*(r["right"]-x0)),
               mix=scale*mix,chem=scale*r["chemistry"],residual=scale*residual,
               mass=-scale*x0*mass_error)
    check(abs(fsum(terms.values())-(x-x0))<=8*ulp(1.),"Specific fraction mismatch")
    return dict(step=int(r["step"]),k=int(r["k"]),T=r["T"],H2=x,HD=r["xhd"],
                donor=r["xp"],incoming=r["right"],excess=r["right"]-max(x,r["xp"]),
                delta=x-x0,**terms)


def attempts(root):
    layout,=read(root,"layout")
    check((layout["iw"],layout["ix0"])==("43","17"),"Unexpected row layout")
    returns=read(root,"returns")
    rows,gm,trials=[read(root,k) for k in ("rows","linear","trials")]
    prev=0
    for i,r in enumerate(returns,1):
        def select(table,key):
            return [line for line in table if int(line[key])==i]
        rr,ll,tt=select(rows,"call"),select(gm,"solve"),select(trials,"solve")
        check(int(r["call"])==i and all(x["dt"]==r["dt"] and x["theta"]==r["theta"] for x in rr),
              "Inconsistent Newton solve")
        check(int(rr[0]["gmres"])==prev and int(rr[-1]["it"])==int(r["niters"]),"Missing iteration")
        for x in ll:
            prev+=int(x["iters"])
            check(prev==int(x["gmres_total"]),"Unaccounted linear work")
        check(prev==int(r["gmres"]),"Missing linear solve")
        for x in rr:
            check(abs(float(x["residual"]))/float(x["scale"])*float(x["weight"])==float(x["largest"]),
                  "Residual reconstruction")
        last=rr[-1]
        yield dict(call=i,h=r["dt"],theta=r["theta"],converged=r["converged"],iterations=r["niters"],
                   gmres=prev-int(rr[0]["gmres"]),cauchy=r["ncauchy"],trials=len(tt),
                   unmet=sum(x["met"]!="true" for x in ll),last_zone=last["zone"],last_eq=last["eq"],
                   before=last["largest"],returned=r["trueres"],dmax=r["dmax"])


def face_counts(rows,last):
    selected=[r for r in rows if int(r["step"])<=last]
    check(len({(r["step"],r["j"]) for r in selected})==len(selected),"Repeated face")
    for name in ("old_H","old_D","old_h2","old_hd","graded_H","graded_D","graded_h2","graded_hd"):
        bad=[r for r in selected if float(r[name])<0]
        yield dict(field=name,negative=len(bad),steps=len({r["step"] for r in bad}),
                   first=min((int(r["step"]) for r in bad),default=None),
                   minimum_negative=min((float(r[name]) for r in bad),default=None))


def main(root,out):
    a,w=inventory(read(root,"cloud"))
    f,v=inventory(read(root,"fine"))
    check(a==2333 and f is None and w["step"]=="2336","Changed onset")
    solves=list(attempts(root/"result"))
    sequence,=read(root/"result","sequence")
    managed=read(root/"input/pin","solver")[0]
    step=sequence["step"]
    accepted=[s for s in solves if s["converged"]=="true"]
    check(int(step)==a and sequence["mode"]=="be_fallback" and
          all(sequence[k]==managed[k] for k in ("step","time_s","time_lo_s","dt_s","mode",
                                                  "rejected_error","rejected_newton","gmres")) and
          sum(s["gmres"] for s in solves)==int(sequence["gmres"]) and
          sum(int(s["iterations"]) for s in accepted)==int(managed["newton"]) and
          all(s["theta"]=="1.0" and s["h"]==sequence["dt_s"] for s in accepted),
          "Different managed history")
    ledger=list(map(transport,read(root,"be")))
    check([r["step"] for r in ledger]==list(range(a,int(w["step"])+1)),"Missing BE state")
    for r,i in zip(ledger,read(root,"cloud")[a:],strict=True):
        check(r["k"]==int(i["k"]) and r["H2"]==float(i["h2"]) and r["HD"]==float(i["hd"]),
              "Inventory and gas replay differ")
    out.mkdir()
    save(out/"transport.csv",ledger)
    save(out/"attempts.csv",solves)
    save(out/"onset.csv",read(root,"cloud")[a-2:]+[v])
    save(out/"faces.csv",face_counts(read(root,"faces"),a-1))
    check(not read(root,"fine_faces"),"Unexpected negative fine face")


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
