"""Use exact binary input values to audit group 2 exchange and local corrections."""
from fractions import Fraction
from itertools import groupby
from math import fsum, isfinite, nextafter, inf, ulp
from pathlib import Path
import sys

from check_formation_transport import closure
from cloud_ir_balance import C_LIGHT
from cloud_spectrum import check
from compare_projection_window import records, save
from compare_cloud_states import differences, read
from refinement_cost import stamp


def numeric(path):
    for row in records(path):
        d = {k:float(v) for k,v in row.items() if k not in ("name","trial")}
        check(all(map(isfinite,d.values())),"Nonfinite input")
        yield {**row,**d}


def balance(r):
    """Hold the tabulated coefficients fixed. Round only when exporting."""
    x = {k:Fraction(v) for k,v in r.items() if type(v) is float}
    e = x["high"]+x["tail"]
    old = x["old"]+x["old_tail"]
    theta = x["theta"]
    mean = theta*e+(1-theta)*old
    check(r["high"]+r["tail"]==r["high"] and r["old"]+r["old_tail"]==r["old"],"Invalid remainder")
    check(r["mean"]==r["theta"]*r["high"]+(1-r["theta"])*r["old"],"Wrong group average")
    m,V,h,c = x["mass"],x["V"],x["dt"],Fraction(C_LIGHT)
    absorption = c*m*x["opacity"]*mean
    emission = m*x["emiss"]
    line = V*x["lines"]
    exchange = absorption-emission-line
    storage = V*(e-old)/h
    transport = sum(x[k] for k in ("stream","advection","wk","edge_div"))
    exact = storage+transport+exchange
    check(r["residual"]==r["rad_tr_g"]+r["xch_g"],"Wrong net group residual")
    scale = abs(absorption-emission)+abs(line)+abs(storage)+sum(
        abs(x[k]) for k in ("stream","advection","wk","edge_div"))
    closure([float(exchange-x["xch_g"])],float(scale))
    closure([float(storage+transport-x["rad_tr_g"])],float(scale))
    # Sensitivity to independent changes of one binary64 spacing in
    # each supplied source coefficient. This is not an error bound.
    unit = m*(c*mean*Fraction(ulp(r["opacity"]))+Fraction(ulp(r["emiss"])))+V*Fraction(ulp(r["lines"]))
    slope = V/h+theta*m*c*x["opacity"]
    return dict(e=e,mean=mean,absorption=absorption,emission=emission,line=line,
                storage=storage,transport=transport,exact=exact,unit=unit,slope=slope,
                arithmetic=exact-x["residual"])


def response(group):
    check([r["trial"] for r in group]==["base","local","lower","upper"],"Missing perturbation")
    base,trial,lower,upper = group
    check(lower["high"]==nextafter(base["high"],-inf) and upper["high"]==nextafter(base["high"],inf)
          and lower["tail"]==upper["tail"]==0,"Wrong neighboring values")
    for r in group:
        check(all(r[k]==base[k] for k in ("name","step","j","k","dt","seconds","theta","V","mass","old",
                                           "old_tail","combined")),"Changed background")
    a,b,l,u = map(balance,group)
    def coefficients(y):
        return y["absorption"]-a["absorption"]*y["mean"]/a["mean"]-(y["emission"]-a["emission"])
    def material(y):
        return coefficients(y)-(y["line"]-a["line"])
    shift = b["e"]-a["e"]
    # A two-word update can incur roundoff on its low component.
    proposed = -base["residual"]/float(a["slope"])
    closure([float(shift),-proposed],abs(proposed)+ulp(base["high"]))
    frozen = a["exact"]+a["slope"]*shift
    check(frozen+material(b)+(b["transport"]-a["transport"])==b["exact"],"Inconsistent response")
    fields = ("absorption","emission","line","storage","transport","exact","arithmetic","unit")
    return dict(name=base["name"],step=int(base["step"]),j=int(base["j"]),shell=int(base["k"]),
                seconds=base["seconds"],combined=int(base["combined"]),residual=base["residual"],
                **{k:float(a[k]) for k in fields},shift_relative=float(shift/a["e"]),
                shift_spacings=float(shift/ulp(base["high"])),frozen=float(frozen),
                continuum_change=float(coefficients(b)),line_change=float(b["line"]-a["line"]),
                transport_change=float(b["transport"]-a["transport"]),new_residual=trial["residual"],
                lower_response=float(material(l)),upper_response=float(material(u)))


def compare_stages(data,out):
    """Require identical two-part clocks and resolve group and density tails."""
    results = []
    original,corrected = data/"paired",data/"group2"
    for a,b in zip(records(original/"sequence.csv"),records(corrected/"sequence.csv"),strict=True):
        check(a["step"]==b["step"] and stamp(a,"time")==stamp(b,"time") and
              a["dt_s"]==b["dt_s"],"Mismatched time grid")
        for label in ("tr","trial"):
            file = f"{label}-{a['step']}.h5"
            c,t,x = read(original/file,precise=True)
            d,u,y = read(corrected/file,precise=True)
            check(c==d and t==u and x["r"]==y["r"],"Different stages")
            if label=="trial":
                check(t==stamp(a,"time"),"Mismatched endpoint")
            for key in ("T","rho","u","x_chem_2","E_2","F_2","E","F","h2_pops"):
                low = None
                if key=="E_2":
                    low = x["radiation_lo"][1::6],y["radiation_lo"][1::6]
                elif key in ("E","rho"):
                    tail = "radiation_lo" if key=="E" else "rho_lo"
                    low = x[tail],y[tail]
                results.append(dict(step=a["step"],stage=label,time_lo_s=t[1],
                                    **differences(t[0],key,x[key],y[key],low)))
    save(out,results)


def analyze(data,out):
    from central_h2_budget import GAMMA, B, C2
    calls = list(numeric(data/"group2"/"proposals.csv"))
    stages = list(groupby_calls(calls))
    sequence = list(records(data/"group2"/"sequence.csv"))
    check(len(stages)==2*len(sequence),"Missing stages")
    for i,s in enumerate(sequence):
        mid,end = stages[2*i:2*i+2]
        check(float(s["rejected_newton"])==float(s["rejected_error"])==0,
              "Cannot match calls across retries")
        check(len(mid)+len(end)+2==int(s["transfers"])+int(s["reuses"]),"Lost H2 calls")
        for batch,theta,h in ((mid,.5,GAMMA),(end,1.,C2)):
            for r in batch:
                check(r["θ"]==theta and r["dt"]==h*float(s["dt_s"]),"Wrong stage time")
                check(r["taken"] in (0,1) and r["eligible"]>0 and r["change"]>=0,"Invalid correction")
                if r["taken"]:
                    check(r["all_after"]<r["all_before"] and r["change"]>0,"Non-improving proposal")
                else:
                    check(r["all_after"]==r["all_before"] and r["group_after"]==r["group_before"],
                          "Rejected correction changed a residual")
    curves = []
    for _,group in groupby(numeric(data/"stage"/"response.csv"),
                            key=lambda r:(r["name"],r["step"],r["j"])):
        curves.append(response(list(group)))
    budgets = list(numeric(data/"stage"/"budget.csv"))
    check(len(curves)==2*len(budgets),"Missing response")
    for i,r in enumerate(budgets):
        mid,end = curves[2*i:2*i+2]
        for x,j,h in ((mid,1,GAMMA*(1+B)),(end,2,C2)):
            check((x["name"],x["step"],x["shell"],x["j"])==(r["name"],r["step"],r["shell"],j),
                  "Wrong peak stage")
            closure([x["seconds"],-h*r["dt_s"]],x["seconds"])
        g2 = fsum(abs(x["residual"]*x["seconds"]) for x in (mid,end))
        check(g2<=r["gross_erg"] and g2<=r["g2"]<=r["absolute_erg"],"Inconsistent group budget")
    totals = []
    for name,group in groupby(budgets,key=lambda r:r["name"]):
        steps = list(group)
        check([r["step"] for r in steps]==list(range(624,628)),"Unexpected time partition")
        peak = max(steps,key=lambda r:r["relative"])
        totals.append(dict(name=name,gross=fsum(x["absolute_erg"] for x in steps),
                           group2=fsum(x["g2"] for x in steps),peak=peak["relative"],step=peak["step"],
                           shell=peak["shell"],group=peak["group"]))
    check([r["name"] for r in totals]==["control","split","paired","group2"],"Wrong comparison")
    out.mkdir()
    save(out/"responses.csv",curves)
    save(out/"totals.csv",totals)


def groupby_calls(calls):
    for _,group in groupby(calls,key=lambda r:(r["θ"],r["dt"])):
        yield list(group)


if __name__=="__main__":
    if sys.argv[1]=="--profiles":
        compare_stages(*map(Path,sys.argv[2:]))
    else:
        analyze(*map(Path,sys.argv[1:]))
