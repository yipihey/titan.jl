"""Check independent local corrections against the 14 saved stages of step 1652."""
from math import fsum, inf, isfinite, nextafter, ulp
from pathlib import Path
import sys

from check_central_energy import STAGES
from cloud_ledger_balance import consistent, rows
from cloud_spectrum import check
from compare_projection_window import records, save

CASES = (("accepted",0), ("continuum",1), ("lines",1), ("lines",2))
SHELLS = range(19,27)
GROUPS = range(1,7)


def measured(path):
    for row in records(path):
        method = row.pop("method")
        data = {k:float(v) for k,v in row.items()}
        check(all(map(isfinite,data.values())), f"Nonfinite entry in {path}")
        yield dict(data,method=method)


def change(a,b):
    return fsum((b["high"],b["low"],-a["high"],-a["low"]))


def validate(a,b,method,g):
    check(b["gain"]-b["transport"]==b["residual"], "Wrong exchange sign")
    check(b["ulp"]==ulp(b["high"]) and b["high"]+b["low"]==b["high"]>0,
          "Invalid energy remainder")
    if method=='accepted' or g>2 or not a["combined"]:
        check((a["high"],a["low"])==(b["high"],b["low"]), "Unmasked correction")
        return
    slope = a["continuum"]+(a["atomic"] if method=="lines" else 0.)
    shift = -a["residual"]/slope
    # The update rounds a double-word sum into the new remainder.
    consistent(change(a,b),shift,max(abs(shift),abs(a["low"]),abs(b["low"])),4)


def boundary(edges,a,b):
    lo,hi = sorted((a["high"],b["high"]))
    left,right = next(edges),next(edges)
    check((left["high"],right["high"])==(lo,hi),"Wrong bracketing energies")
    for x,y in ((left,hi),(right,lo)):
        check(all(x[key]==a[key] for key in ("n","i","j","k","g")), "Unmatched pair")
        half = (y-x["high"])/2
        tail = half if x["high"]+half==x["high"] else nextafter(half,0.)
        check(x["low"]==tail and x["high"]+tail==x["high"], "Not adjacent")
    r,s = (x["gain"]-x["transport"] for x in (left,right))
    jump = right["line_gain"]-left["line_gain"]
    return dict(**{k:int(a[k]) for k in ("n","i","j","k","g")},delta=change(left,right),
                continuous=change(left,right)*(a["continuum"]+a["atomic"]),
                left=r,right=s,atomic=jump,other=fsum((s,-r,-jump)))


def integrate(n,method,p,seq):
    def integral(key):
        return fsum(b[key]*b["h"]*b["weight"] for b in seq)
    ir,optical,other = map(integral,("ir","optical","other"))
    return dict(n=n,method=method,passes=p,ir=ir,optical=optical,
                other=other,gross=fsum((ir,optical,other)),
                **{key:max(b[key] for b in seq)
                   for key in ("change","gas_error","total_error","total_shift")})


def inspect(probe,work,limits,out):
    bands = iter(rows(probe/"bands.csv"))
    summary = measured(work/"summary.csv")
    response = measured(work/"response.csv")
    edges = iter(rows(work/"boundary.csv"))
    table = records(limits)
    totals,brackets = [],[]
    for n in (1,2,4):
        by_case = {case:[] for case in CASES}
        for i in range(1,n+1):
            step = {k:float(v) for k,v in next(table).items() if k!="family"}
            check((step["n"],step["i"])==(n,i),"Wrong refinement")
            for j,(frac,wt) in enumerate(STAGES,1):
                base,first = {},{}
                for method,p in CASES:
                    rec = next(summary)
                    def match(x):
                        check((x["n"],x["i"],x["j"],x["method"],x["pass"])==
                              (n,i,j,method,p),"Mismatched stage or proposal")
                    match(rec)
                    check(rec["h"]==frac*step["dt_s"] and rec["weight"]==wt,"Wrong time weight")
                    by_case[method,p].append(rec)
                    for k in SHELLS:
                        for g in GROUPS:
                            x = next(response)
                            match(x)
                            check((x["k"],x["g"])==(k,g),"Unexpected group")
                            if p==0:
                                y = next(bands)
                                check(all(y[key]==x[key] for key in
                                          ("n","i","j","k","g","residual","transport"))
                                      and x["gain"]==y["exchange"],"Accepted rows changed")
                                base[k,g] = x
                            a = (first if p==2 else base)[k,g]
                            validate(a,x,method,g)
                            if method=="lines" and p==1:
                                first[k,g] = x
                            lo,hi = sorted((a["high"],x["high"]))
                            if method=="continuum" and nextafter(lo,inf)==hi:
                                brackets.append(boundary(edges,a,x))
            gross = fsum(b[key]*b["h"]*b["weight"] for b in by_case["accepted",0][-2:]
                         for key in ("ir","optical","other"))
            consistent(gross,step["gross_rad_erg"],gross,2*101*6)
        for (method,p),seq in by_case.items():
            totals.append(integrate(n,method,p,seq))
    check(all(next(it,None) is None for it in (table,bands,summary,response,edges)),
          "Extra measurements")
    out.mkdir()
    save(out/"totals.csv",totals)
    save(out/"boundaries.csv",brackets)


if __name__=="__main__":
    inspect(*map(Path,sys.argv[1:]))
