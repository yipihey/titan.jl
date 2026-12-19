"""Check identical control inputs for the direct atomic line arithmetic experiment."""
from math import fsum
from pathlib import Path
import sys

from check_formation_exchange import CASES, SHELLS, GROUPS, integrate, measured, validate
from cloud_ledger_balance import rows, consistent
from cloud_spectrum import check
from compare_projection_window import save


def matched(a,b,keys):
    check(all(a[k]==b[k] for k in keys.split()), f"Unmatched {keys}")


def powers(a,b):
    # The thermal gain is continuum plus signed line gain, each rounded
    # once before addition. Only the line power changes at fixed state.
    scale = max(abs(x[key]) for x in (a,b) for key in ("gain","line_gain"))
    consistent(fsum((b["gain"],-a["gain"],a["line_gain"],-b["line_gain"])),0.,scale,2)


def boundaries(control,trial):
    edges = zip(rows(control/"boundary.csv"),rows(trial/"boundary.csv"),strict=True)
    for (a,x),(b,y) in zip(edges,edges,strict=True):
        for orig,new in ((a,x),(b,y)):
            matched(orig,new,"n i j k g high low")
            check(orig["line_gain"]==new["original"],"Original line power changed")
            powers(orig,new)
        matched(x,y,"n i j k g")
        check(x["high"]<y["high"], "Reversed interval")
        r,s = (b["gain"]-b["transport"] for b in (x,y))
        yield dict(**{key:int(x[key]) for key in ("n","i","j","k","g")},
                   original=y["original"]-x["original"],rounded=y["rounded"]-x["rounded"],
                   full=y["line_gain"]-x["line_gain"],left=r,right=s)


def stages(control,trial,shells):
    samples = zip(*(measured(root/"response.csv") for root in (control,trial)),strict=True)
    stats = zip(*(measured(root/"summary.csv") for root in (control,trial)),strict=True)
    for n in (1,2,4):
        cases = {case:[] for case in CASES}
        energy = {k:[] for k in SHELLS}
        for i in range(1,n+1):
            for j in (1,2):
                base,first = {},{}
                for m,p in CASES:
                    ref,s = next(stats)
                    matched(ref,s,"n i j method pass h weight")
                    check((n,i,j,m,p)==tuple(s[key] for key in ("n","i","j","method","pass")),
                          "Wrong stage")
                    cases[m,p].append(s)
                    for k in SHELLS:
                        for g in GROUPS:
                            a,b = next(samples)
                            matched(a,b,"n i j method pass k g combined")
                            matched(s,b,"n i j method pass")
                            check((b["k"],b["g"])==(k,g),"Wrong shell or band")
                            if p==0:
                                matched(a,b,"high low continuum atomic")
                                powers(a,b)
                                if g>2:
                                    matched(a,b,"gain line_gain transport")
                                base[k,g] = b
                            validate((first if p==2 else base)[k,g],b,m,g)
                            if (m,p)==("lines",1):
                                first[k,g] = b
                                energy[k].append((s["h"]*s["weight"],b))
        for (m,p),seq in cases.items():
            yield integrate(n,"fixed" if p==0 else m,p,seq)
        for k,data in energy.items():
            shells.append(dict(n=n,k=k,**{key:fsum(h*b[key] for h,b in data)
                                         for key in ("gain","transport","residual")}))
    check(next(stats,None) is None and next(samples,None) is None,"Extra stages")


def compare(control,trial,out):
    jumps = list(boundaries(control,trial))
    check(len(jumps)==54,"Incomplete boundary set")
    shells = []
    totals = list(stages(control,trial,shells))
    out.mkdir()
    save(out/"jumps.csv",jumps)
    save(out/"totals.csv",totals)
    save(out/"shells.csv",shells)


if __name__=="__main__":
    compare(*map(Path,sys.argv[1:]))
