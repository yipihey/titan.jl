"""Audit radiation equation closure and fixed-material sensitivity on Run 93."""
from decimal import localcontext
from fractions import Fraction as Q
import math
from pathlib import Path
import sys

from central_h2_budget import GAMMA, B, C2
from check_exchange_install import compare, require, rows, save, spectrum
from check_exchange_refinement import identical
from check_native_surface_window import solution
from cloud_ray_balance import balance, history, ray_grid
from compare_cloud_states import read

C = 29979245800.
CASES = (("free/bins-1",1,True), ("refine/bins-1",1,False), ("refine/bins-2",2,False))


def check_term(r):
    """Exact binary inputs, including the low part of the trapezoidal mean."""
    require(all(map(math.isfinite,r.values())) and r["energy"] >= 0 and
            min(r["volume"],r["dt"],r["dm"],r["slope"]) > 0, "Invalid stage")
    theta = r["theta"]
    require(theta in (0.5,1.), "Unknown stage")
    energy = r["energy"]
    mean = Q(theta)*Q(energy)+(1-Q(theta))*Q(r["prior"])
    p = Q(C)*Q(r["opacity"])
    exact = (p*mean-Q(r["emiss"]))*Q(r["dm"])
    # Allow rounding of two product remainders, their sum and the mass
    # multiplication. Include second-order error on the absorption scale
    # when the true net power is below one spacing of either gross term.
    tol = 4*math.ulp(float(exact))+4*math.ulp(1.)*math.ulp(float(p*mean*Q(r["dm"])))
    require(float(mean)==r["mean"] and abs(exact-Q(r["continuum"])) <= tol, "Bad exchange")
    slope = r["volume"]/r["dt"] + theta*r["dm"]*(C*r["opacity"])
    root = energy-r["residual"]/slope
    eligible = r["g"] > 1 and energy > 0 and math.isfinite(root) and root > 0
    require(slope==r["slope"] and r["trial"]==(root if eligible else energy), "Bad diagonal")
    delta = -r["residual"]/slope
    spacing = abs(math.nextafter(energy,math.copysign(math.inf,delta))-energy)
    return dict(absorption_erg_s=float(p*mean*Q(r["dm"])),
                atomic_erg_s=-r["line"]*r["volume"],
                shift=delta,spacings=delta/spacing,
                local_fraction=delta/energy if energy else None)


def inspect(folder,steps,budget,grid,angles):
    probe = iter(rows(folder/"probe.csv"))
    powers = iter(rows(folder/"powers.csv"))
    for event,record in zip(steps,budget,strict=True):
        n,dt = int(event["step"]),event["dt_s"]
        require((n,dt)==(record["step"],record["dt_s"]), "Mixed step budgets")
        actual = {(k,g):next(powers) for k in range(1,102) for g in range(1,7)}
        totals = []
        for theta,h,weight,key in ((.5,GAMMA*dt,1+B,"tr_erg_s"),(1.,C2*dt,1.,"bdf_erg_s")):
            name = "mid" if theta==.5 else "step"
            path = folder/f"{name}-{n}.h5"
            cfg,_,state = read(path,precise=True)
            initial,radii,bath,shells = grid
            require(cfg==initial and state["r"]==radii, "Wrong radiation grid")
            angular = balance(bath,shells,history(path,len(shells)),state["E_1"],state["ir_lo"])
            angles.append(dict(step=n,theta=theta,**angular))
            for (k,g),power in actual.items():
                r = next(probe)
                require((power["step"],power["shell"],power["group"])==(n,k,g) and
                        (r["step"],r["theta"],r["k"],r["g"],r["dt"])==(n,theta,k,g,h)
                        and r["energy"]==state[f"E_{g}"][k-1] and power[key]==r["residual"],
                        "Different radiation row or stage")
                stats = check_term(r)
                totals.append(dict(**r,**stats,erg=h*weight*abs(r["residual"]),
                                   trial_erg=h*weight*abs(r["updated"])))
        shell = int(record["shell"])
        peak = [r for r in totals if r["k"]==shell]
        require(math.isclose(math.fsum(r["erg"] for r in peak),record["gross_erg"],
                             rel_tol=12*math.ulp(1.)), "Unmatched shell power")
        # Group 1 has its own implicit angular solve and low word.
        continuum = [r for r in totals if r["g"]>1]
        yield dict(step=n,shell=shell,relative=record["relative"],
                   energy_erg=record["energy_erg"],gross_erg=record["gross_erg"],
                   continuum_abs_erg=math.fsum(r["erg"] for r in continuum),
                   trial_abs_erg=math.fsum(r["trial_erg"] for r in continuum),
                   rounded_erg=math.fsum(r["erg"] for r in continuum if abs(r["spacings"])<=.5),
                   ir_abs_erg=math.fsum(r["erg"] for r in totals if r["g"]==1)),peak
    require(next(probe,None) is None and next(powers,None) is None, "Extra rows")


def audit(root,archive,out):
    source = root/"pair"
    grid = ray_grid(archive/"ck_000000000.h5")
    costs,profiles,terms,peaks,ends,angles = [],[],[],[],{},[]
    arms = ("control","all","ir")
    for arm in arms:
        for count,(name,bins,free) in zip((1,2,4),CASES,strict=True):
            d = archive/arm/name
            result = solution(source,d,425,427,bins,control=False,final_only=free)
            steps = list(rows(d/"steps.csv"))
            budget = list(rows(d/"radiation_budget.csv"))
            spectrum(d,budget)
            if arm=="control" and count<=2:
                original = root/("candidate" if free else "split")/"bins-1"
                for r in steps:
                    f = f"step-{int(r['step'])}.h5"
                    identical(original/f,d/f)
                for f in ("powers.csv","radiation_budget.csv","conservation.csv","lines.csv"):
                    require((original/f).read_bytes()==(d/f).read_bytes(), "Different control "+f)
            label = arm+str(count)
            checks = []
            for entry,peak in inspect(d,steps,budget,grid,checks):
                terms.append(dict(case=label,**entry))
                peaks.extend(dict(case=label,**r) for r in peak)
            angles.extend(dict(case=label,**r) for r in checks)
            def total(key):
                return sum(int(r[key]) for r in steps)
            costs.append(dict(case=label,steps=len(steps),retries=total("retries"),
                              gmres=total("gmres"),transfers=total("transfers"),
                              max_ratio=max(b["relative"] for b in budget),
                              radiation_erg=math.fsum(b["absolute_erg"] for b in budget),
                              imbalance_erg=math.fsum(r["abs_imbalance"] for r in result),
                              escaped_erg=math.fsum(r["escaped_erg"] for r in result)))
            ends[label]=d/f"step-{result[-1]['step']}.h5"
    pairs = [(a+n,b+n) for a,b in (("control","all"),("all","ir"),("control","ir")) for n in "124"]
    pairs += [(a+n,a+m) for a in arms for n,m in (("2","1"),("4","2"))]
    for left,right in pairs:
        profiles.extend(dict(left=left,right=right,**p) for p in compare(ends[left],ends[right]))
    out.mkdir()
    for file,items in (("cost",costs),("profiles",profiles),("terms",terms),("peaks",peaks),
                       ("angles",angles)):
        save(out/(file+".csv"),items)


if __name__=="__main__":
    with localcontext() as context:
        context.prec = 64
        audit(*map(Path,sys.argv[1:]))
