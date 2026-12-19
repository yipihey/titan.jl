"""Reconcile fixed-grid energy terms with accepted states, including the held H2 loss."""
from hashlib import sha256
from itertools import groupby
from math import fsum, isfinite, pi
from pathlib import Path
import subprocess
import sys

from check_hot_background import A_RAD, C, fluxes
from cloud_ledger_balance import consistent, rows
from cloud_prefix import attributes, clock_after
from cloud_retry_cost import GAMMA, C2
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import records, save

SHELLS = (1, 2, 3, 4, 18, 20, 29)
B_BDF = (1-GAMMA)**2/(GAMMA*(2-GAMMA))
STAGES = ((GAMMA, 1+B_BDF), (C2, 1.))
POWERS = ("advection pressure visc kinetic kin_adv history convection conduction "
          "turbulent nuclear neutrinos gravity radiation h2").split()


def surface(root):
    for step, raw in zip(range(1494,1503), records(root/"surface.csv"), strict=True):
        file = checkpoint(root/"window", step)
        check(sha256(file.read_bytes()).hexdigest()==raw.pop("sha256"), "Wrong cloud file")
        r = {key:float(value) for key,value in raw.items()}
        _, clock, s = read(file, precise=True)
        bath = A_RAD*54.5**4
        u = s["u"][-1]
        e = s["E_1"][-1]
        check(step==r["step"] and clock==(r["time_s"],r["time_lo_s"])
              and r["T"]==54.5 and r["T_min"]==min(s["T"]) and r["T_outer"]==s["T"][-1]
              and r["crossing_s"]==s["r"][-1]/C and r["incident"]==C*bath/4
              and r["excess"]==((e-bath)+s["ir_lo"][-1])/bath
              and r["advection"]==u*bath and r["pressure"]==u*(r["f"]*e)
              and r["comoving"]==s["F_1"][-1] and r["edge"]==0
              and r["net"]==r["comoving"]+r["advection"]+r["pressure"], "Surface mismatch")
        yield dict(step=step, min_K=r["T_min"], excess=r["excess"], net=r["net"],
                   net_over_incoming=r["net"]/r["incident"], crossing_s=r["crossing_s"])


def check_stage(r, s, before, k, j, h, weight):
    a,b = s["r"][k-1:k+1]
    v = 4*pi/3*(b-a)*(b*b+b*a+a*a)
    left,right = 4*pi*a*a, 4*pi*b*b
    u = s["u"][k-1:k+1]
    if j==1:
        u = [0.5*x+0.5*y for x,y in zip(u,before["u"][k-1:k+1],strict=True)]
    check((r["j"],r["k"],r["h"],r["weight"])==(j,k,h,weight)
          and r["T"]==s["T"][k-1] and r["rho"]==s["rho"][k-1]
          and r["mass"]==r["rho"]*v and u==[r["ulo"],r["uhi"]], "Stage state mismatch")
    check(r["pressure"]==-r["p"]*(right*u[1]-left*u[0])
          and r["convection"]==left*r["Fleft"]-right*r["Fright"], "Wrong work or flux")


def integrate(mode,n,k,history,width):
    last = history[-1]
    ref = last["E0"]
    check(all(r["E0"]==ref for r in history), "Changing energy reference")
    def total(key, absolute=False):
        terms = (r[key]*(r["h"]*r["weight"]) for r in history)
        return fsum(map(abs,terms) if absolute else terms)
    powers = {key:total(key) for key in POWERS}
    delta = last["mass"]*(last["e"]-ref)
    storage = total("storage")-ref*total("rate")
    combined = fsum([*powers.values(),total("combined"),-ref*total("massrow")])
    gross = fsum(total(key,True) for key in POWERS) + total("combined",True)
    # Scale the arithmetic test to the original stored energy as well as
    # gross throughputs. It tests the identity, never the physical error.
    scale = gross+last["mass"]*(abs(last["e"])+abs(ref))+abs(ref)*total("rate",True)
    for x in (storage,combined):
        consistent(x,delta,scale,len(history)*(len(POWERS)+4))
    # The sign of flow_in is outward, i.e. into this shell at the left face.
    # Separate reversals before integration to expose advective cancellation.
    flow = {}
    for sign, name in ((1,"outward"),(-1,"inward")):
        part = [r for r in history if sign*r["flow_in"]>0]
        mass = [r["h"]*r["weight"]*r["flow_in"] for r in part]
        flow[name+"_g"] = fsum(mass)
        flow[name+"_erg"] = fsum(m*(r["e_left"]-ref) for m,r in zip(mass,part,strict=True))
    speeds = [r["ulo"] for r in history]
    dt_sound = max(r["h"]/STAGES[int(r["j"])-1][0]*r["cs"]/width for r in history)
    return dict(mode=mode,n=n,k=k,steps=int(last["i"]),T=last["T"],rho=last["rho"],
                change=delta,**powers,combined=total("combined"),gross=gross,
                storage_gap=storage-delta,budget_gap=combined-delta,
                exchange=total("exchange"),gas=total("gas"),rad_defect=total("rad_defect"),
                gas_abs=total("gas",True),replay_abs=total("replay",True),
                peak_u=max(abs(r["uhi"]) for r in history),dt_sound=dt_sound,
                left_reversals=sum(x*y<0 for x,y in zip(speeds,speeds[1:])),**flow)


def audit(root, mode, n, block, *, shells=SHELLS, folder=None, window=None, first=1495,
          control=None):
    cloud = mode=="cloud"
    folder = folder or root/mode/str(n)
    if cloud:
        window = window or root/"window"
        start = checkpoint(window,first)
        stop = checkpoint(window,first+1)
        target = read(stop,precise=True)[1]
        if n==1:
            subprocess.run(["h5diff","-q",stop,(control or folder)/f"trial-{first+1}.h5"],check=True)
        steps = list(records(folder/"sequence.csv"))
        held = iter(rows(folder/"held.csv"))
    else:
        start = Path(__file__).parent/"fixtures/abn02/deuterium.h5"
        target = clock_after(read(start,precise=True,include_h2=False)[1],
                             float(attributes(start,"/meta/dt_next")[0])/32)
        steps = [r for r in records(root/mode/"steps.csv") if int(r["n"])==n]
    _, clock, old = read(start,precise=True,include_h2=cloud)
    history = {k:[] for k in shells}
    for i, step in enumerate(steps,1):
        idx = first+i if cloud else i
        dt = float(step["dt_s" if cloud else "dt_used"])
        check(int(step["step" if cloud else "i"])==idx and dt>0,"Missing step")
        losses = []
        for j,(factor,weight) in enumerate(STAGES,1):
            name = "tr" if j==1 else ("trial" if cloud else "end")
            _, epoch, s = read(folder/f"{name}-{idx}.h5",precise=True,include_h2=cloud)
            check(old["r"]==s["r"],"Moving mesh")
            if cloud:
                loss = {}
                for k in range(1,len(s["T"])+1):
                    line = next(held)
                    check((line["step"],line["j"],line["k"])==(idx,j,k),"Misordered H2")
                    loss[k] = line
                    losses.append(factor*dt*weight*line["loss"])
            prior = None
            for k in shells:
                raw = next(block)
                thermal = raw.pop("thermal")
                r = {key:float(value) for key,value in raw.items() if key!="mode"}
                check(thermal in ("true","false") and all(map(isfinite,r.values()))
                      and r["i"]==i and r["h2"]==(-loss[k]["loss"] if cloud else 0), "Invalid row")
                check_stage(r,s,old,k,j,factor*dt,weight)
                if cloud:
                    # H2 is added before gravity in the solve and afterward
                    # in the replay. Allow one rounding per addition.
                    check(thermal=="true" and r["replay"]==loss[k]["residual"]-r["combined"],
                          "Wrong accepted energy row")
                    scale = abs(r["storage"])+fsum(abs(r[key]) for key in POWERS)
                    consistent(r["replay"],0.,scale,2)
                if prior and k==prior["k"]+1:
                    check(prior["flow_out"]==r["flow_in"] and prior["e_right"]==r["e_left"],
                          "Face not shared")
                e0 = r["E0"]
                check(r["advection"]==r["flow_in"]*(r["e_left"]-e0)
                      -r["flow_out"]*(r["e_right"]-e0), "Energy reference mismatch")
                prior = r
                history[k].append(r)
        if cloud:
            consistent(fsum(losses),float(step["held_erg"]),fsum(map(abs,losses)),len(losses))
        check(epoch==clock_after(clock,dt),"Incorrect clock")
        old, clock = s,epoch
    check(clock==target and next(block,None) is None and (not cloud or next(held,None) is None),
          "Incomplete interval")
    for k, series in history.items():
        yield integrate(mode,n,k,series,old["r"][k]-old["r"][k-1])


def angular(root):
    _,_,s = read(checkpoint(root/"window",1496))
    data = fluxes(root/"infrared.csv",[1,2,4],dict(radius_cm=s["r"][-1]))
    for n, subset in groupby(data,lambda r:int(r["parts"])):
        pairs = iter(subset)
        energy = []
        errors = []
        for step in records(root/"cloud"/str(n)/"sequence.csv"):
            for factor,weight in STAGES:
                r = next(pairs)
                check(r["seconds"]==factor*float(step["dt_s"])*weight, "Stage time mismatch")
                energy.append(r["energy"])
                errors.append(abs(r["mismatch"]))
        check(next(pairs,None) is None,"Extra fluxes")
        yield dict(parts=n,net_erg=fsum(energy),max_flux_difference=max(errors),
                   min_bath_ratio=min(r["min_ratio"] for r in data if r["parts"]==n))


def budgets(root,file,expect):
    blocks = groupby(records(root/file),lambda r:(r["mode"],int(r["n"])))
    for (key,block),pair in zip(blocks,expect,strict=True):
        check(key==pair, "Missing grid")
        yield from audit(root,*key,block)


def main(root,out):
    out.mkdir()
    save(out/"boundary.csv",surface(root))
    save(out/"angular.csv",angular(root))
    trials = [(m,n) for m,levels in (("first",(32,128,256)),("finer_start",(512,1024)),
                                    ("finest_start",(2048,)),("temperature",(32,128,256)))
              for n in levels]
    save(out/"historical.csv",budgets(root,"burning.csv",trials))
    save(out/"cloud.csv",budgets(root,"regular.csv",[("cloud",n) for n in (1,2,4)]))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
