"""Recover the central H₂ balance from the accepted solver stages.

python3 -B scripts/central_h2_budget.py RUN CENTRAL_H2.csv > balance.csv
The file can record a restarted interval. Check its endpoints against
the original checkpoint sequence. x counts hydrogen nuclei in H₂.
"""
import csv
from itertools import groupby
import math
from pathlib import Path
import sys

from cloud_prefix import STAGES, clock, file_digest, pinned_provenance
from compare_cloud_states import read, shell_volume

GAMMA = 2-math.sqrt(2)
B = (1-GAMMA)**2/(GAMMA*(2-GAMMA))
C2 = (1-GAMMA)/(2-GAMMA)
KEYS = ("stage_s","old_g","old_x","new_g","new_x","row_x","mass_in_g_s",
        "advection_g_s","mixing_g_s","chemistry_g_s","mass_residual_g_s","tracer_residual_g_s")


FIELDS = ("initial_g","final_g","initial_x","final_x","delta_x","advection_x","mixing_x",
          "chemistry_x","mass_gap_g","tracer_gap_g","closure_x","row_residual_x",
          "normalization_x","accounting_gap_x")


def integrate_powers(mode,dt,powers):
    """Convert ordered H₂ stage powers in erg/s to accepted energy in erg."""
    if mode not in STAGES or len(powers)!=len(STAGES[mode]):
        raise ValueError("Incorrect number of H₂ stages for integration method")
    # Preserve the order of operations used by _with_budget in H2Coupling.jl.
    power = GAMMA*(1+B)*powers[0]+C2*powers[1] if mode=="trbdf2" else powers[0]
    if not (0<dt<math.inf and math.isfinite(dt*power)):
        raise ValueError("Invalid line energy")
    return dt*power


def tracer_change(m0,x0,m,x,dm,adv,mix,chem):
    """Use one initial fraction across the interval to remove advective dilution."""
    mass_gap = m-m0-dm
    tracer_gap = math.fsum((m*x,-m0*x0,-adv,-mix,-chem))
    result = dict(delta_x=x-x0,advection_x=(adv-x0*dm)/m,mixing_x=mix/m,
                  chemistry_x=chem/m,mass_gap_g=mass_gap,tracer_gap_g=tracer_gap,
                  closure_x=(tracer_gap-x0*mass_gap)/m)
    if not all(map(math.isfinite,result.values())):
        raise ValueError("Nonfinite H₂ budget")
    return result


def check_row(r):
    """Compare in grams so large time derivatives cannot hide a bad term."""
    h = r["stage_s"]
    if not (all(map(math.isfinite,r.values())) and h>0 and r["new_g"]>0 and
            0<=r["new_x"]<=1 and 0<=r["row_x"]<=1):
        raise ValueError("Invalid central stage")
    mass = (r["new_g"],-r["old_g"],-h*r["mass_in_g_s"],-h*r["mass_residual_g_s"])
    tracer = (r["new_g"]*r["row_x"],-r["old_g"]*r["old_x"],-h*r["advection_g_s"],
              -h*r["mixing_g_s"],-h*r["chemistry_g_s"],-h*r["tracer_residual_g_s"])
    for name,terms in (("mass",mass),("tracer",tracer)):
        # Count the two storage products, subtraction and division, up
        # to three source additions and the conversion back to grams.
        # The residual itself is measured, with no accuracy cut on it.
        scale = math.fsum(map(abs,terms))
        if not math.isfinite(scale) or abs(math.fsum(terms))>8*math.ulp(scale):
            raise ValueError("Inconsistent central "+name+" equation")


def balance(records,mode,time,dt):
    if mode not in STAGES or tuple(r["stage"] for r in records)!=STAGES[mode]:
        raise ValueError("Wrong central H₂ stages")
    if not (0<dt<math.inf and math.isfinite(time)) or any(
            (float(r["time_s"]),float(r["dt_s"]))!=(time,dt) for r in records):
        raise ValueError("Inconsistent central H₂ clocks")
    rows = [{k:float(r[k]) for k in KEYS} for r in records]
    for r in rows:
        check_row(r)
    m0,x0 = rows[0]["old_g"],rows[0]["old_x"]
    if not (m0>0 and 0<=x0<=1):
        raise ValueError("Invalid initial shell")
    m,x = rows[-1]["new_g"],rows[-1]["new_x"]
    if mode=="trbdf2":
        mid,end = rows
        if (mid["stage_s"],end["stage_s"])!=(GAMMA*dt,C2*dt):
            raise ValueError("Invalid TR-BDF2 durations")
        # Extrapolate conserved quantities, never the fraction by itself.
        # This history can have a negative abundance, unlike a saved state.
        mg,mxg = mid["new_g"],mid["new_g"]*mid["new_x"]
        ms = mg+B*(mg-m0)
        if (ms==0 or end["old_g"]!=ms or end["old_x"]!=(mxg+B*(mxg-m0*x0))/ms):
            raise ValueError("Wrong BDF2 history")
        weights = (1/math.sqrt(2),1-1/math.sqrt(2))
    else:
        if rows[0]["stage_s"]!=dt:
            raise ValueError("Invalid Euler duration")
        weights = (1.,)
    def integral(field):
        return math.fsum(dt*w*r[field+"_g_s"] for w,r in zip(weights,rows,strict=True))
    dm,adv,mix,chem = map(integral,("mass_in","advection","mixing","chemistry"))
    result = tracer_change(m0,x0,m,x,dm,adv,mix,chem)
    raw = (integral("tracer_residual")-x0*integral("mass_residual"))/m
    # The stage equations see the softmax at zero update. BDF history
    # and checkpoints instead use the saved fraction. Keep this difference.
    correction = math.fsum((1+B if i<len(rows)-1 else 1)*r["new_g"]*
                           (r["new_x"]-r["row_x"]) for i,r in enumerate(rows))/m
    return dict(initial_g=m0,final_g=m,initial_x=x0,final_x=x,**result,
                row_residual_x=raw,normalization_x=correction,
                accounting_gap_x=math.fsum((result["closure_x"],-raw,-correction)))


def groups(path, *, live=False):
    with path.open() as stream:
        lines = (line for line in stream if line.endswith("\n")) if live else stream
        previous = None
        pending = False
        for step,group in groupby(csv.DictReader(lines),key=lambda r:int(r["step"])):
            if pending:
                raise ValueError("Missing central H₂ endpoint before next step")
            if step<1 or previous is not None and step!=previous+1:
                raise ValueError("Nonconsecutive central H₂ history")
            previous = step
            rows = list(group)
            pending = rows[-1]["stage"]!="endpoint"
            yield step,rows
        if previous is None and not live:
            raise ValueError("Empty central H₂ history")


def checkpoint(root,k):
    path = root/"ck"/f"ck_{k:09d}.h5"
    cfg,t,s = read(path)
    j,time,dt = clock(path)
    if k!=j or time!=t:
        raise ValueError("Mismatched checkpoint clock")
    m = s["rho"][0]*shell_volume(*s["r"][:2])
    return cfg,t,dt,m,s["x_chem_2"][0]


def verified(root,path,*,include_mode=False):
    with (root/"solver.csv").open() as f:
        solver = {int(r["step"]):r for r in csv.DictReader(line for line in f if line.endswith("\n"))}
    prev = None
    for step,rows in groups(path):
        if prev is None:
            prev = checkpoint(root,step-1)
        current = checkpoint(root,step)
        cfg,t,dt,m,x = current
        saved = solver[step]
        if (prev[0]!=cfg or prev[1]+dt!=t or
                (t,dt)!=(float(saved["time_s"]),float(saved["dt_s"]))):
            raise ValueError("Unmatched interval")
        values = balance(rows,saved["mode"],t,dt)
        if (values["initial_g"],values["initial_x"],values["final_g"],values["final_x"])!=(*prev[3:],m,x):
            raise ValueError("Wrong central shell endpoints")
        if include_mode:
            values["mode"] = saved["mode"]
        yield dict(step=step,time_s=t,dt_s=dt,**values)
        prev = current


def replay(root,manifest,path):
    sha = file_digest(path)
    rows = list(verified(root,path,include_mode=True))
    if file_digest(path)!=sha:
        raise ValueError("Central H₂ stages changed during verification")
    steps = range(rows[0]["step"]-1,rows[-1]["step"]+1)
    return dict(rows=rows,sha256=sha,provenance=pinned_provenance(root,manifest,steps))


if __name__=="__main__":
    writer = None
    for row in verified(*map(Path,sys.argv[1:])):
        if writer is None:
            writer = csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
