"""Compare collapse clocks in units of a shared initial central free-fall time."""
import csv
from math import fsum, isclose, log, pi, sqrt
from pathlib import Path
import sys

from collapse import central, MH
from compare import rows
from gravity import G


def crossings(root, thresholds):
    diag = iter(rows(root/"diagnostics.csv"))
    left = next(diag)
    if float(left["step"]) != 0 or float(left["time_s"]) != 0:
        raise ValueError("need initial cloud")
    if not thresholds or thresholds[0] <= MH*10**float(left["logn_c"]) or any(
            a >= b for a,b in zip(thresholds, thresholds[1:])):
        raise ValueError("need increasing thresholds above initial density")
    wall = 0.
    index = 0
    for step, s in enumerate(rows(root/"solver.csv"),1):
        right = next(diag,None)
        if right is None or int(s["step"]) != step or float(right["step"]) != step:
            raise ValueError("history gap")
        dt = float(s["dt_s"])
        clock = fsum(float(right[k])-float(left[k]) for k in ("time_s","time_lo_s"))
        if (dt<=0 or not isclose(clock,dt,rel_tol=1e-12) or
            any(float(right[k])!=float(s[k]) for k in ("time_s","time_lo_s","dt_s"))):
            raise ValueError("inconsistent clock")
        wall += float(s["wall_s"])
        while MH*10**float(right["logn_c"]) >= thresholds[index]:
            target = thresholds[index]
            samples = []
            for d in (left,right):
                rho,temp,x = central(root,int(float(d["step"])))
                if not isclose(temp,float(d["T_c"])) or not isclose(rho,MH*10**float(d["logn_c"])):
                    raise ValueError("checkpoint mismatch")
                samples.append((rho,temp,x))
            (a,t,x),(b,u,y) = samples
            if not a < target <= b:
                raise ValueError("unbracketed crossing")
            f = log(target/a)/log(b/a)
            yield target,step,float(left["time_s"]),float(left["time_lo_s"])+f*dt,dt,t+f*(u-t),x+f*(y-x),wall
            index += 1
            if index == len(thresholds):
                return
        left = right


def report(roots):
    tff = sqrt(3*pi/(32*G*central(roots[0],0)[0]))
    thresholds = [10.**i for i in range(-19,-1)]
    reference = {}
    for i,root in enumerate(roots):
        for target,step,time,low,dt,temp,x,wall in crossings(root,thresholds):
            if i == 0:
                reference[target] = time,low,dt
            if target not in reference:
                raise ValueError("reference ends before comparison")
            rt,rl,rdt = reference[target]
            yield [i,target,step,fsum((time,low))/tff,fsum((time,-rt,low,-rl))/tff,
                   dt/tff,rdt/tff,temp,x,wall]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("run rho_c right_step age_tff delay_tff bracket_tff ref_bracket_tff T_K xH2 wall_s".split())
    for row in report(list(map(Path,sys.argv[1:]))):
        writer.writerow([f"{x:.16g}" for x in row])
