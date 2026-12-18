"""Audit the extra local proposal without advancing any corrected stage."""
from itertools import groupby
import math
from pathlib import Path
import sys

from cloud_boundary_work import records
from cloud_retry_cost import C2, GAMMA, flag
from cloud_spectrum import check
from compare_projection_window import save

B = (1-GAMMA)**2/(GAMMA*(2-GAMMA))


def stages(folder,parts):
    stages = records(folder/"stages.csv")
    groups = groupby(records(folder/"rows.csv"),lambda r:int(r["j"]))
    for i,s,(j,rows) in zip(range(1,2*parts+1),stages,groups,strict=True):
        check(i==j==int(s["j"]) and float(s["θ"])==(0.5 if i%2 else 1.),"Stage order")
        data = list(rows)
        check([(int(r["k"]),int(r["g"])) for r in data]==
              [(k,g) for k in range(1,102) for g in range(1,7)],"Shell or group order")
        for key in ("initial","proposed"):
            total = 0.
            for r in data:
                total += abs(float(r[key]))
            check(total==float(s[key]) and math.isfinite(total),"Changed stage sum")
        if flag(s,"passed"):
            check(flag(s,"same") and flag(s,"gas") and 0<float(s["change"])<=float(s["room"])
                  and float(s["proposed"])<float(s["initial"]),"Invalid proposal")
        yield s,data


def audit(root,mode_name):
    for parts in (1,2,4):
        name = str(parts)
        folder = root/mode_name/name
        # The observer requires exact state equality in Julia.
        for f in ("sequence.csv","radiation.csv"):
            check((folder/f).read_bytes()==(root/"late"/name/f).read_bytes(),"Replay changed")
        samples = iter(stages(folder,parts))
        if mode_name=="allprobe":
            for r,t in zip(records(root/"probe"/name/"rows.csv"),records(folder/"rows.csv"),strict=True):
                check(all(r[key]==t[key] for key in ("j","k","g","combined","masked","initial")),
                      "Different pre-correction residual")
                if flag(r,"combined"):
                    check(r["shift"]==t["shift"],"Combined proposal changed")
                else:
                    check(float(r["shift"])==0.,"Unexpected separate proposal")
        for i,budget in enumerate(records(folder/"radiation.csv"),1):
            (a,left),(b,right) = next(samples),next(samples)
            dt = float(budget["dt_s"])
            check(int(budget["step"])==706+i and float(a["dt"])==dt*GAMMA and
                  float(b["dt"])==dt*C2,"Stage clocks")
            passes = [flag(s,"passed") for s in (a,b)]
            results = {}
            for mode in ("initial","proposed","passing"):
                # This is a frozen stage pair. The second stage does
                # not inherit a changed midpoint in any of these sums.
                tr,en = (("initial" if mode=="initial" or (mode=="passing" and not p) else "proposed")
                         for p in passes)
                sums = [0.]*101
                inner = outer = lw = 0.
                for x,y in zip(left,right,strict=True):
                    k,g = int(x["k"]),int(x["g"])
                    value = abs(dt*GAMMA*(1+B)*float(x[tr]))+abs(dt*C2*float(y[en]))
                    sums[k-1] += value
                    if k<=14:
                        inner += value
                    if 31<=k<=33:
                        outer += value
                    if g==3:
                        lw += value
                total = 0.
                for val in sums:
                    total += val
                if mode=="initial":
                    check(total==float(budget["absolute_erg"]) and
                          sums[int(budget["shell"])-1]==float(budget["gross_erg"]),"Wrong budget")
                results[mode+"_erg"] = total
                results[mode+"_inner14"] = inner
                results[mode+"_shell31_33"] = outer
                results[mode+"_lw"] = lw
            yield dict(mode=mode_name,parts=parts,step=706+i,mid_pass=passes[0],end_pass=passes[1],**results)
        check(i==parts and next(samples,None) is None,"Missing steps")


if __name__=="__main__":
    root,out = map(Path,sys.argv[1:])
    save(out,(row for name in ("probe","allprobe") for row in audit(root,name)))
