"""Join the graded chemistry trials to the original two-part clocks."""
from itertools import groupby
from math import fsum, isfinite
from pathlib import Path
import sys

from cloud_prefix import clock_after
from cloud_retry_cost import GAMMA, C2
from cloud_spectrum import check
from compare_projection_window import save
from verification_csv import records


def clock(row):
    return float(row["time_s"]),float(row["time_lo_s"])


def targets(diag,n):
    time=clock(diag[0])
    for d in diag[1:]:
        for _ in range(n):
            time=clock_after(time,float(d["dt_s"])/n)
            yield time
        check(time==clock(d),"Subdivision changed the reference clock")


def stage_check(row,group):
    h=float(row["dt_s"])
    mode=row["mode"]
    if mode=="trbdf2":
        expected=[("midpoint",GAMMA*h,0.5),("endpoint",C2*h,1.)]
    else:
        check(mode in ("be","be_fallback"),"Unexpected step mode")
        expected=[("be",h,1.)]
    check([(s["stage"],float(s["h"]),float(s["theta"])) for s in group]==expected,
          "Missing or altered stages")
    for s in group:
        check(row["step"]==s["step"] and int(s["k"])==32,"Different step or shell")
        v={k:float(x) for k,x in s.items() if k!="stage"}
        check(all(map(isfinite,v.values())),"Nonfinite gas stage")
        check(v["storage"]-v["adv"]-v["mix"]-v["chem"]==v["res"],"Unclosed H2 equation")
        check(0<=v["low"]<=v["free"] and (v["zone"]!=v["k"] or v["low"]==v["free"]),
              "Invalid neutral minimum")
        # Free H and H bound in H2 use the same hydrogen-nucleus inventory.
        # HD is normalized to deuterium and has its own unit interval.
        check(0<=v["fraction"]<=1 and v["free"]<=1-v["fraction"] and 0<=v["hd"]<=1,
              "Invalid hydrogen or deuterium inventory")
        check(0<=v["left"]<=1 and 0<=v["right"]<=1,"Invalid molecular flux")


def budgets(sequence,radiation):
    for r,rad in zip(sequence,radiation,strict=True):
        check(all(r[k]==rad[k] for k in ("step","dt_s")),"Mismatched radiation data")
        change,work,sources,res=(float(r[k]) for k in ("dE_tot","flux_work","src_net","imbalance"))
        check(change+work-sources==res,"Corrupted total energy budget")
        ratio=float(rad["gross_erg"])/float(rad["energy_erg"])
        check(0<=ratio==float(rad["relative"]) and isfinite(ratio),"Invalid shell radiation ratio")
    def total(key):
        return fsum(float(r[key]) for r in sequence)
    return dict(imbalance_erg=total("imbalance"),escaped_erg=total("escaped_erg"),
                abs_imbalance_over_work=fsum(abs(float(r["imbalance"])) for r in sequence)/
                                        fsum(abs(float(r["flux_work"])) for r in sequence),
                peak_radiation=max(float(r["relative"]) for r in radiation))


def compare(root,n,diag):
    trials=root/(f"n{n}" if n else "adaptive")
    sequence=list(records(trials/"sequence.csv"))
    audit=list(records(trials/"audit.csv"))
    stages=[list(g) for _,g in groupby(audit,key=lambda s:s["step"])]
    before=clock(diag[0])
    goals=list(targets(diag,n)) if n else [clock(diag[-1])]
    if not n:
        check(float(sequence[0]["cap_s"])>=float(sequence[0]["proposal_s"]),
              "First adaptive proposal was capped")
    at=0
    endpoints={}
    for i,(r,group) in enumerate(zip(sequence,stages,strict=True),int(float(diag[0]["step"]))+1):
        check(int(r["step"])==i and int(r["goal"])==at+1 and at<len(goals),"Missing substep")
        after=clock(r)
        check(before<after<=goals[at] and clock_after(before,float(r["dt_s"]))==after,
              "Invalid trial clock")
        stage_check(r,group)
        if after==goals[at]:
            at+=1
            if not n or at%n==0:
                end=diag[at//n if n else -1]
                endpoints[int(float(end["step"]))]=group[-1]
        before=after
    check(at==len(goals),"Incomplete window")
    def total(k):
        return sum(int(r[k]) for r in sequence)
    stats=dict(n=n,steps=len(sequence),stages=len(audit),newton=total("accepted_newton"),
               gmres=total("gmres"),transfers=total("transfers"),reuses=total("reuses"),
               newton_retries=total("rejected_newton"),error_retries=total("rejected_error"),
               be=sum(r["mode"]!="trbdf2" for r in sequence),
               min_free=min(float(s["low"]) for s in audit),
               peak_residual=max(abs(float(s["scaled"])) for s in audit),
               legacy_overshoot=max(float(s["legacy"])-1 for s in audit))
    stats.update(budgets(sequence,list(records(trials/"radiation.csv"))))
    return stats,endpoints


def main(root,reference,out):
    diag=list(records(reference/"diagnostics.csv"))
    check([float(d["step"]) for d in diag]==list(range(2332,2337)),"Different reference window")
    coarse,a=compare(root,1,diag)
    fine,b=compare(root,2,diag)
    work=[coarse,fine]
    adaptive={}
    if (root/"adaptive").exists():
        stats,adaptive=compare(root,0,diag)
        work.append(stats)
    rows=[]
    for i,s in a.items():
        row=dict(step=i)
        for name in ("T","fraction","hd","free","right"):
            x,y=float(s[name]),float(b[i][name])
            row[name]=x
            row[name+"_fine"]=y
            row[name+"_delta"]=y-x
            if adaptive:
                row[name+"_adaptive"]=float(adaptive[i][name]) if i in adaptive else None
        rows.append(row)
    out.mkdir()
    save(out/"comparison.csv",rows)
    save(out/"work.csv",work)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
