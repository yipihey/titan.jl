"""Separate arithmetic and physical sensitivity on the paired group 2 evaluations."""
from fractions import Fraction as F
from math import fsum, isfinite, ulp
from pathlib import Path
import sys

from check_material_response import C, mean
from cloud_spectrum import check
from compare_projection_window import records, save


def numbers(path):
    for row in records(path):
        sample = {k:float(v) for k,v in row.items()}
        check(all(map(isfinite,sample.values())), "Nonfinite sample")
        yield sample


def exact(r, occ=None):
    # Isolate rounding after the occupation has been evaluated. The
    # two-photon column already includes the reverse degeneracy factor.
    o = F(r["occupation"]) if occ is None else occ
    u,l = F(r["nu"]),F(r["nl"])
    if r["photons"]==1:
        l *= F(r["g_ratio"])*F(r["w"])
        return F(r["pref"])*(u+(u-l)*o)
    check(r["photons"]==2, "Unknown line")
    return F(r["pref"])*(u-l*o)


def oracle(r,energy):
    ratio = energy*F(r["norm"])
    factor = F(r["boltz"])/F(r["om"])
    if r["photons"]==2:
        factor *= ratio*F(r["g_ratio"])*F(r["w"])
    return exact(r,ratio*factor)


def transitions(lines, a, b, old, new):
    before,after = ([r for r in lines if r["band"]==i] for i in (0,2))
    largest = 0.
    for data,x,m in ((before,a,old),(after,b,new)):
        totals = [0.,0.,0.]
        for r in data:
            totals[int(r["atom"])-1] += r["net"]
            for key,energy in (("rounded",F(x["E2"])),("full",mean(m))):
                gold = float(oracle(r,energy))
                largest = max(largest,abs(gold-r[key])/ulp(gold))
        check(totals==[x["H"],x["He1"],x["He2"]] and totals[0]+totals[1]+totals[2]==x["line"],
              "Transition reconstruction failed")
    occ = pop = F(0)
    balmer = []
    for r,s in zip(before,after,strict=True):
        check(all(r[k]==s[k] for k in ("atom","u","l","photons","pref","g_ratio","w","ev")),
              "Different line or coefficient")
        bridge = exact(r,F(s["occupation"]))
        occ += bridge-exact(r)
        pop += exact(s)-bridge
        if (r["atom"],r["upper_n"],r["lower_n"])==(1,3,2):
            balmer.append(s["net"]-r["net"])
    change = F(b["line"])-F(a["line"])
    check(largest==0, "A compensated result differs from the rounded rational value")
    def difference(key):
        return fsum(s[key]-r[key] for r,s in zip(before,after,strict=True))
    return dict(measured=float(change),balmer=fsum(balmer),occupation=float(occ),
                populations=float(pop),rounding=float(change-occ-pop),
                reciprocal=difference("alternate"),rounded=difference("rounded"),
                full=difference("full"),max_ulp=largest)


def analyze(folder, detail):
    inputs = list(numbers(folder/"inputs.csv"))
    material = {(r["theta"],r["k"],r["band"]):r for r in numbers(detail/"material.csv")
                if r["g"]==2 and r["band"] in (0,2)}
    check(len(inputs)==len(material)==116,"Missing paired shells")
    for row in inputs:
        m = material[row["theta"],row["k"],row["band"]]
        check(m["mean"]==row["E2"] and m["line"]==row["line"]==row["H"]+row["He1"]+row["He2"],
              "Material mismatch")
    for t in (.5,1.):
        a,b = (r for r in inputs if r["theta"]==t and r["k"]==18)
        check(all(a[k]==b[k] for k in a if k not in ("band","E2","line","H","He1","He2")),
              "Material changed")
        def data(name):
            return [r for r in numbers(folder/"lines"/(name+".csv")) if r["theta"]==t]
        old,new = (material[t,18,i] for i in (0,2))
        terms = transitions(data("lines"),a,b,old,new)
        slopes = data("slopes")
        deriv = slopes[0]["derivative"]
        check([r["p"] for r in slopes]==list(range(8,53,4)) and
              all(r["primal"]==a["line"] and r["derivative"]==deriv
                  and (r["high"]-r["low"])/(r["right"]-r["left"])==r["slope"] for r in slopes),
              "Invalid derivative data")
        neighbors = data("neighbors")
        spacing = ulp(a["E2"])
        check([r["j"] for r in neighbors]==list(range(-16,17)) and
              all(r["energy"]==a["E2"]+r["j"]*spacing for r in neighbors)
              and neighbors[16]["line"]==a["line"] and neighbors[15]["line"]==b["line"]
              and neighbors[15]["energy"]==b["E2"], "Wrong energy neighbors")
        reversals = sum(r["line"]<s["line"] for r,s in zip(neighbors,neighbors[1:]))
        check(old["kap"]==new["kap"] and old["emiss"]==new["emiss"], "Continuum changed")
        delta = float(mean(new)-mean(old))
        dt, = (float(r["dt"]) for r in records(detail/"exchange.csv")
               if float(r["theta"])==t and r["k"]=="18" and r["g"]=="2")
        relative = -t*a["volume"]*deriv/(a["volume"]/dt+t*C*a["dm"]*old["kap"])
        yield dict(theta=t,**terms,derivative=deriv,fd16_relative=abs(slopes[2]["slope"]/deriv-1),
                   reversals=reversals,full_shift_ulp=delta/spacing,predicted_ulp=-spacing*deriv,
                   predicted_full=delta*deriv,relative_slope=relative)


if __name__=="__main__":
    folder,detail,out = map(Path,sys.argv[1:])
    save(out,analyze(folder,detail))
