"""Compare accepted curvature with step halving and local H2 kinetics."""
from itertools import groupby
from fractions import Fraction
from math import exp, expm1, fsum, isfinite, log, log1p, ulp
from pathlib import Path
import sys

from check_cloud_error import estimate, signed_log_error
from cloud_spectrum import check
from compare_projection_window import records, save

SCHEMES = ("resolve","joint")
PARTS = (1,2,4)
SPECIES = ("","H+","H2","He+","He++","D+","HD")


def family(r):
    return SPECIES[r["component"]] if r["family"]=="x" else r["family"]


def normalized(coarse,fine,scale_from=None):
    # Use the same fixed scale and weight as the coarse step at this
    # coordinate. A change in the denominator cannot hide a difference.
    diff = fine["after"]-coarse["after"]
    ref = coarse if scale_from is None else scale_from
    if coarse["family"] in ("u","w"):
        change = diff/ref["scale"]
    else:
        change = log1p(diff/(coarse["after"]+ref["scale"]))
    return abs(change)*ref["weight"]/ref["rtol"]


def sample(row):
    q = {k:float(v) for k,v in row.items() if k not in ("scheme","label")}
    check(all(map(isfinite,q.values())),"Nonfinite rates")
    check(q["nH2"]==.5*q["nH_tot"]*q["x"] and 0<q["root"]<1,"Wrong molecular sample")
    # Titan uses exp(lnK + log(nH2)). Allow an ulp in log and the
    # addition, propagated through exp, plus the two product paths.
    forward = q["collider"]*q["available"]**2
    reverse = q["collider"]*q["nH2"]*exp(q["lnK"])
    ln = log(q["nH2"])
    rounding = reverse*expm1(ulp(ln)+ulp(q["lnK"]+ln))+8*ulp(max(forward,reverse))
    check(abs(q["net"]-(forward-reverse))<=rounding,"Neutral pair mismatch")
    channels = [q[name] for name in ("hm","ion","net","electron","lw","hd")]
    check(abs(q["total"]-fsum(channels))<=8*ulp(sum(map(abs,channels))),"Inconsistent total")
    # d(net)/d nH2 for fixed collider, availability ratio and K.
    rate = q["collider"]*(4*q["available"]**2/q["nH"]+exp(q["lnK"]))
    return dict(row,departure=q["x"]-q["root"],dx_s=2*q["total"]/q["nH_tot"],neutral_s=1/rate)


def diagnostic(r,samples):
    pre,material,tr,end = samples
    check([s["label"] for s in samples]==["before","material","tr","after"],"Stage order")
    check(all(int(s["k"])==r["k"] and int(s["step"])==r["step"] and float(s["dt"])==r["dt"]
              for s in samples),"Wrong reaction sample")
    check([float(s["x"]) for s in samples]==[r["before"],(r["before"]+r["mid"])/2,
                                              r["mid"],r["after"]],"Wrong stage abundances")
    # Only the estimator is re-evaluated. This is not a corrected state.
    original = signed_log_error(r,r["scale"],r["mid"])
    stationary = signed_log_error(r,r["scale"],float(tr["root"]))
    return dict(score=original,stationary=stationary,shift=original-stationary,
                tr_departure=tr["departure"],material_departure=material["departure"],
                final_departure=end["departure"],material_dx_s=material["dx_s"],
                tr_dx_s=tr["dx_s"],final_dx_s=end["dx_s"],neutral_s=material["neutral_s"])


def table(stream,previous):
    data = {}
    for line in stream:
        r = {k:float(v) for k,v in line.items() if k not in ("scheme","family")}
        check(all(map(isfinite,r.values())),"Nonfinite term")
        r["family"] = line["family"]
        for key in ("parts","index","step","k","component"):
            r[key] = int(line[key])
        idx = r["family"],r["k"],r["component"]
        check(idx not in data,"Repeated error entry")
        if previous is not None:
            check(previous[idx]["after"]==r["before"],"Discontinuous trajectory")
        estimate(r)
        data[idx] = r
    return data


def audit(source,molecules,dest):
    grid = {(f,k,c) for f,n in (("T",0),("rho",0),("E",6),("x",6),("y",19))
            for k in range(1,102) for c in (range(1,n+1) if n else (0,))}
    grid.update((f,k,0) for f in ("u","w") for k in range(2,102))
    def key(x):
        return x["scheme"],int(x["parts"]),int(x["index"])
    groups = groupby(records(source),key)
    chemistry = groupby(records(molecules),key)
    peaks,signals,states,halving,fixed,interface = [],[],[],[],[],[]
    initial = None
    duration = None
    for scheme in SCHEMES:
        coarse = {}
        for parts in PARTS:
            prev = None
            current = {}
            elapsed = Fraction(0)
            for i in range(1,parts+1):
                ident,stream = next(groups)
                cid,rows = next(chemistry)
                check(ident==cid==(scheme,parts,i),"Misaligned schedules")
                info = dict(scheme=scheme,parts=parts,index=i)
                data = table(stream,prev)
                check(data.keys()==grid,"Incorrect estimator coverage")
                if i==1:
                    values = {k:r["before"] for k,r in data.items()}
                    if initial is None:
                        initial = values
                    check(initial==values,"Different starting state")
                prev = current[i] = data
                if parts==1:
                    full = data
                winner = max(data.values(),key=lambda r:r["value"])
                if duration is None:
                    duration = winner["dt"]
                elapsed += Fraction(winner["dt"])
                # The third quarter target rounds once. Require exact
                # elapsed time at every point used for step halving.
                if i==parts or i%2==0:
                    check(elapsed==Fraction(duration)*i/parts,"Different comparison times")
                check(all(r["dt"]==winner["dt"] and r["emax"]==winner["value"]
                          and r["step"]==1458+i and r["rtol"]==winner["rtol"]
                          for r in data.values()),"Controller or interval mismatch")
                h2 = max((r for r in data.values() if family(r)=="H2"),key=lambda r:r["value"])
                samples = list(map(sample,rows))
                for field in ("T","rho"):
                    a = data[field,h2["k"],0]
                    check([float(s[field]) for s in samples]==[
                        a["before"],(a["before"]+a["mid"])/2,a["mid"],a["after"]],
                        "Mismatched material state")
                ir = data["E",32,1]
                interface.append(dict(**info,**{k:ir[k] for k in
                                      ("dt","before","mid","after","weight","scale","value")},
                                      unweighted=ir["value"]/ir["weight"]))
                states.extend(samples)
                signals.append(dict(**info,dt=winner["dt"],winner=family(winner),
                                    site=winner["k"],component=winner["component"],
                                    emax=winner["value"],k=h2["k"],**diagnostic(h2,samples)))
                best = {}
                for r in data.values():
                    f = family(r)
                    if f not in best or r["value"]>best[f]["value"]:
                        best[f] = r
                for f,r in sorted(best.items()):
                    peaks.append(dict(**info,field=f,k=r["k"],component=r["component"],
                                      score=r["value"],weight=r["weight"],scale=r["scale"]))
                if i%2:
                    continue
                old = coarse[i//2]
                for f in sorted(best):
                    members = [k for k,r in old.items() if family(r)==f]
                    def error(k):
                        return normalized(old[k],data[k])
                    idx = max(members,key=error)
                    a,b = old[idx],data[idx]
                    halving.append(dict(**info,field=f,k=a["k"],component=a["component"],
                                        difference=b["after"]-a["after"],normalized=error(idx),
                                        score=a["value"],peak_score=max(old[k]["value"] for k in members)))
                    if i==parts:
                        def common(k):
                            return normalized(old[k],data[k],full[k])
                        ref = max(members,key=common)
                        fixed.append(dict(**info,field=f,k=ref[1],component=ref[2],
                                          normalized=common(ref),coarse=old[ref]["after"],
                                          fine=data[ref]["after"],weight=full[ref]["weight"],
                                          scale=full[ref]["scale"]))
            coarse = current
    check(next(groups,None) is None and next(chemistry,None) is None,"Extra records")
    dest.mkdir()
    for name,data in (("peaks",peaks),("h2",signals),("states",states),("halving",halving),
                      ("fixed",fixed),("interface",interface)):
        save(dest/(name+".csv"),data)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    audit(*map(Path,sys.argv[1:]))
