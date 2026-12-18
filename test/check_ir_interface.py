"""Audit the two-sided IR face experiments. Offline Run 99 replays."""
from decimal import Decimal, localcontext
from itertools import product
from math import exp, expm1, fsum, isfinite, pi, sqrt
from pathlib import Path
import sys

from check_ir_reference import coupled
from check_hot_background import C, A_RAD
from check_precision_defect import read, records, checkpoint, save
from cloud_ledger_balance import consistent, rows
from cloud_prefix import pinned_provenance
from cloud_spectrum import check
from cloud_ray_balance import balance, weights, history


def first_arrival(medium):
    """Characteristic solution at twice the 33-to-34 radial flight time.

    Keep the laboratory targets fixed. For every ray reaching 33 only
    the first inward passage through 34 can contribute by this time.
    """
    r = [0.] + [row["r"] for row in medium]
    a, b, outer = r[32:35]
    gap = b-a
    # A response from any face inside 33 has to go there and back.
    # The innermost possible turn within 32 uses the last annulus.
    check(min(outer-b,2*(a-r[31]),4*sqrt(a*a-r[31]**2)/3)>gap,
          "Source edge or a reflected path may already contribute")
    check(all(row["tie"]==1 for row in medium[33:]),"Other active exterior face")
    chi, q = medium[33]["chi"], medium[33]["q"]
    def integral(radius,left,right):
        # Mean half-height over a projected annulus. Decimal avoids
        # cancellation for central chords at very small impact radius.
        x, l, u = map(Decimal,(radius,left,right))
        def cube(y):
            return ((x-y)*(x+y)).sqrt()**3
        return 2*(cube(l)-cube(u))/(3*(u*u-l*l))
    terms = []
    with localcontext() as ctx:
        ctx.prec = 90
        for l,u in zip(r[:32],r[1:33],strict=True):
            length = float(integral(b,l,u)-integral(a,l,u))
            available = max(0.,2*gap-length)
            incident = q*(-expm1(-chi*available))/chi
            transmitted = incident*exp(-medium[32]["chi"]*length)
            terms.append(-C*((u-l)*(u+l)/(4*a*a))*transmitted)
    direct = fsum(terms)
    # Every ray crossing 34 has equal additional incident intensity at
    # any one time before gap/c. The face jump cancels it if constrained.
    return direct, direct if medium[32]["tie"]==1 else 0.


def inspect_case(folder,root,step):
    pinned_provenance(root,root/"pin/prefix.sha256",range(step,step+2))
    _,_,s = read(checkpoint(root,step),precise=True)
    medium = list(rows(folder/"steady.csv"))
    n = len(medium)
    bath = A_RAD*54.5**4
    r = s["r"]
    check(len(r)==n+1==102 and r[0]==0,"Wrong radial mesh")
    for i,m in enumerate(medium,1):
        check(m["k"]==i and m["r"]==r[i] and m["comoving"]==s["F_1"][i]
              and m["bath"]==bath and 0<=m["tie"]<=1,"Wrong stationary input")
        a = pi*r[i]**2*m["jump"]
        consistent(m["power"],m["raw_prediction"]+a,abs(a)+abs(m["raw_prediction"]),4*n)
        if m["tie"]==1:
            check(m["jump"]==0,"Correction to direct transport")
    direct,exact = first_arrival(medium)
    steady = C*medium[31]["raw_prediction"]/(4*pi*r[32]**2)
    eq = list(rows(folder/"equilibrium.csv"))
    signals = list(rows(folder/"signals.csv"))
    release = list(records(folder/"release.csv"))
    check(len(eq)==8 and len({v["h"] for v in eq})==8,"Incomplete equilibrium schedule")
    for v in eq:
        consistent(v["reference"],steady,steady,4)
        consistent(v["flux"],steady,steady,n)
    check([(v["k"],v["depth"],v["factor"]) for v in signals]==
          list(product((34,30),(8,32,128,512,2048,8192),(.5,2))),"Missing single-stage probes")
    for v in signals:
        check(v["delta"]==v["flux"]-v["base"],"Wrong response")
        if v["depth"]>=128:
            check(v["frozen"]==v["delta"]==0,"Early single-stage propagation")
    check([(int(v["k"]),float(v["factor"]),float(v["tau"]),v["seed"]) for v in release]==
          list(product((0,33,34),(1,.5,.25,0),(1/16,1,16),("checkpoint","steady"))),
          "Missing release probes")
    for v in release:
        check(float(v["active"])==float(v["mismatch"])==0,"Nonzero transparent correction")
    pulse = list(records(folder/"pulse.csv"))
    check([(int(v["k"]),int(v["p"]),float(v["fraction"]),v["changed"]) for v in pulse]==
          list(product((30,34),(1,2,4,8,16,32),(.125,2),("false","true"))),"Incomplete pulse")
    all_tests = eq+signals+release+pulse
    def maximum(key):
        return max(float(v[key]) for v in all_tests if key in v)
    for v in all_tests:
        check(float(v["incoming"])>0 and float(v["low"])>0,"Nonpositive beam")
        check(0<=float(v["defect"])<n*sys.float_info.epsilon and
              0<=float(v["segment_error"])<n*sys.float_info.epsilon,"Angular closure failure")
    pairs = {}
    for v in records(folder/"space.csv"):
        k,bins,p = map(int,(v["k"],v["bins"],v["p"]))
        t = float(v["fraction"])
        key = k,bins,p,t,v["fixed"]
        gap = max(r[k-1]-r[32],r[32]-r[k])
        check(float(v["h"])==gap*t/p and float(v["low"])>0,"Wrong pulse state")
        count = n*(n+1)//2+(bins-1)*sum(range(min(k,32),max(k,33)+1))
        check(int(v["segments"])==count and 0<=float(v["error"])<n*sys.float_info.epsilon,
              "Bad segment quadrature")
        consistent(float(v["steady"]),steady,steady,n)
        if v["changed"]=="false":
            check(key not in pairs,"Duplicate control")
            pairs[key] = [float(v["flux"])]
        else:
            check(v["changed"]=="true" and len(pairs[key])==1,"Missing control")
            pairs[key].append(float(v["flux"]))
    wanted = set(product((30,34),(1,2,4,8,16,32),(8,32),(.125,2),("false",)))
    wanted.update(product((34,),(1,2,4,8,16,32,64,128),(32,),(2,),("false","true")))
    wanted.update(product((34,),(16,32,64,128),(128,),(2,),("false","true")))
    check(pairs.keys()==wanted,"Missing spatial tests")
    changes = []
    for (k,bins,p,t,fixed),(base,alt) in pairs.items():
        consistent(base,steady,steady,n*p)
        difference = alt-base
        ref = 0. if t<1 else exact if fixed=="true" else None
        changes.append(dict(step=step,k=k,bins=bins,steps=p,crossings=t,fixed=fixed,
                            response=difference,reference=ref,
                            scaled_error=None if ref is None else abs(difference-ref)/abs(direct)))
    return dict(step=step,steady=steady,max_equilibrium=max(abs(v["flux"]-steady) for v in eq),
                early_single=max(abs(v["delta"]) for v in signals if v["depth"]>=128),
                releases=len(release),max_balance=maximum("defect"),max_path=maximum("segment_error"),
                max_pressure=maximum("pressure"),max_condition=maximum("condition"),
                min_incoming=min(float(v["incoming"]) for v in all_tests),
                weight34=medium[32]["tie"],unconstrained=direct,fixed=exact),changes


def gradients(folder,step):
    data = list(records(folder/"gradient.csv"))
    check(len(data)==48 and len({v["h"] for v in data})==3,"Incomplete derivative probes")
    for name in ("power","jump","pressure","mean"):
        probes = [v for v in data if v["name"]==name]
        check(len({(v["h"],v["dx"]) for v in probes})==12,"Missing derivative")
        for v in probes:
            ratio = float(v["error"])/float(v["scale"])
            check(int(v["step"])==step and 0<=ratio==float(v["relative"]) and isfinite(ratio),
                  "Wrong directional comparison")
        yield dict(step=step,name=name,worst=max(float(v["relative"]) for v in probes))


def endpoints(data):
    with localcontext() as ctx:
        ctx.prec = 90
        _,_,s = read(checkpoint(data/"surge",1396),precise=True)
        grid = weights(s["r"])
        bath = Decimal(A_RAD*54.5**4)
        for label,sub in (("control","candidate"),("interface","joint")):
            for parts in (1,2,4):
                for step in range(1397,1397+parts):
                    path = data/sub/str(parts)/f"trial-{step}.h5"
                    _,_,v = read(path,precise=True)
                    check(v["r"]==s["r"],"Mesh changed")
                    a = balance(bath,grid,history(path,len(grid)),v["E_1"],v["ir_lo"],zone=32)
                    yield dict(method=label,parts=parts,step=step,**a)


def verify(data,late,out):
    check(__debug__,"Python assertions required")
    summary,arrival,derivative = [],[],[]
    for step,root in ((1396,data/"source"),(1551,late/"window")):
        folder = data/f"case{step}"
        record,changes = inspect_case(folder,root,step)
        summary.append(record)
        arrival.extend(changes)
        derivative.extend(gradients(folder,step))
    check(checkpoint(data/"surge",1396).read_bytes()==checkpoint(data/"source",1396).read_bytes(),
          "Different branch states")
    out.mkdir()
    save(out/"steady.csv",summary)
    save(out/"arrival.csv",arrival)
    save(out/"gradient.csv",derivative)
    save(out/"energy.csv",endpoints(data))
    coupled(data/"surge",data/"candidate",data,out,methods=("joint",))


if __name__=="__main__":
    verify(*map(Path,sys.argv[1:]))
