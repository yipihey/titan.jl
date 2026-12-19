"""Independently check the atomic balance at the archived LW peaks."""
from decimal import Decimal, localcontext
from math import fsum, ulp
from pathlib import Path
import sys

from cloud_ledger_balance import consistent, rows
from cloud_spectrum import check
from compare_projection_window import save


def reference(lines,stage):
    # Re-evaluate the direct line products from their binary64 inputs.
    # The H, He I and He II level populations are held fixed.
    exact = []
    result = []
    sums = {key:[0.,0.,0.] for key in ("net","rounded","full")}
    for line in lines:
        check(line["band"]==3 and line["theta"]==0.5,"Wrong line sample")
        check(line["atom"] in (1,2,3),"Unknown atom")
        for key,parts in sums.items():
            parts[int(line["atom"])-1] += line[key]
        def power(e):
            scale = e*Decimal(line["norm"])
            b,w = Decimal(line["boltz"]),Decimal(line["w"])
            nu,nl = Decimal(line["nu"]),Decimal(line["nl"])
            lower = nl*Decimal(line["g_ratio"])*w
            if line["photons"]==1:
                occ = scale*b/Decimal(line["om"])
                rate = nu*(1+occ)-lower*occ
            else:
                check(line["photons"]==2,"Bad photon count")
                rate = nu-lower*scale*scale*b
            return Decimal(line["pref"])*rate
        rounded = power(Decimal(stage["mean"]))
        full = power(Decimal(stage["mean"])+Decimal(stage["tail"]))
        exact.append(full)
        result.append(dict(atom=int(line["atom"]),u=int(line["u"]),l=int(line["l"]),
                           photons=int(line["photons"]),ev=line["ev"],exact=float(full),
                           raw_error=float(Decimal(line["net"])-full),
                           rounded_error=float(Decimal(line["rounded"])-rounded),
                           direct_error=float(Decimal(line["full"])-full)))
    check(result,"No LW transitions found")
    for key,name in (("net","raw"),("rounded","rounded"),("full","direct")):
        a,b,c = sums[key]
        check(a+b+c==stage[name],"Line list does not reproduce "+name)
    # Allow a rounding at each line and summation, including the final
    # signed addition of the low-word correction after the cache read.
    consistent(float(sum(exact)),stage["actual"],float(sum(map(abs,exact))),len(exact)+2)
    return result,sum(exact)


def audit(native,folder,out):
    records = []
    for r,s in zip(rows(native),rows(folder/"fixed.csv"),strict=True):
        check(all(r[k]==s[k] for k in ("n","i","part","k","continuous","slope"))
              and (r["E"],r["tail"],r["volume"])==(s["high"],s["low"],s["V"]),
              "Unmatched native stage")
        check(s["actual"]==s["rounded"]+s["derivative"]*s["tail"],"Missing tail")
        for high,low,slope in (("trial","trial_tail","continuous"),("root","root_tail","slope")):
            terms = (s["high"],s["low"],-s["base"]/s[slope])
            check(fsum(terms)==s[high] and s[high]+s[low]==s[high],"Changed leading word")
            consistent(fsum((*terms,-s[high])),s[low],
                       abs(s["low"])+abs(terms[-1])+abs(s[high]-s["high"]),3)
        records.append(dict(n=int(r["n"]),i=int(r["i"]),part=int(r["part"]),k=int(r["k"]),
                            crossed=int(r["E"]!=r["trial"]),native=r["base"],native_post=r["post"],
                            wide=s["base"],continuous_post=s["post"],slope_post=s["corrected"],
                            direct_gap=s["actual"]-s["direct"],
                            product=s["rounded"]-s["raw"],remainder=s["actual"]-s["rounded"],
                            predicted=s["V"]*(s["raw"]-s["actual"]),
                            observed=s["base"]-r["base"],
                            shift_ulps=-s["base"]/s["slope"]/ulp(s["high"])))
    check(len(records)==30,"Missing stages")
    stage, = (s for s in rows(folder/"fixed.csv") if (s["n"],s["i"],s["part"])==(2,1,1))
    with localcontext() as ctx:
        ctx.prec=90
        products,total=reference(rows(folder/"lines.csv"),stage)
        print("Total LW line power density",total)
        for key in ("raw","rounded","actual","direct"):
            print(key,stage[key],float(Decimal(stage[key])-total))
    out.mkdir()
    save(out/"response.csv",records)
    save(out/"products.csv",products)


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:]))
