"""Check a continuous native time refinement against every prescribed clock.

Usage: compare_cloud_window.py RUN PIN SERIES START STOP BINS [BINS ...] [--prefix]
Print one row for each accepted state. reference_step is empty between
archived clocks. No interpolation in time or alteration of trial states.
Use --prefix only if STOP is an earlier complete endpoint in a longer run.
Use --hd CATALOG WHEEL to integrate the HD comparison at the accepted states
and separately with only the original sample times on that same trajectory.
For a projected window give its directory, anchor and stop, then a single
0. The anchor is reproduced exactly and excluded from energy totals.
"""
import argparse
import csv
import math
from pathlib import Path
import subprocess
import sys

from abn02_compare import YEAR, interpolate, profiles, snapshot
from cloud_boundary_work import records
from cloud_retry_cost import GAMMA
from cloud_hd_opacity import evaluator
from cloud_prefix import attributes, clock, clock_after, pinned_provenance
from compare_cloud_states import read
from compare_hd_loss import vertices
from refinement_cost import check_proposals, counts


def targets(root,start,stop,bins):
    if bins not in (1,2,4) or not 0<=start<stop:
        raise ValueError("Expected a native subdivision and a nonempty window")
    def get(i):
        k,t,dt,lo = clock(root/"ck"/f"ck_{i:09d}.h5",precise=True)
        if i!=k:
            raise ValueError("Wrong reference step")
        return (t,lo),dt
    here,_ = get(start)
    for step in range(start+1,stop+1):
        end,dt = get(step)
        for _ in range(bins):
            goal = clock_after(here,dt/bins)
            if not here<goal<=end:
                raise ValueError("Bad subdivision")
            yield goal,step if goal==end else None
            here = goal
        if here!=end:
            raise ValueError("Subdivision missed original clock")


def hd_integral(evaluate,initial):
    """One trapezoid series. Each call spans the last two sampled states."""
    previous = evaluate(initial)
    energy = {"fit":[], "thin":[]}
    def add(current,duration):
        nonlocal previous
        for k,values in energy.items():
            field = k+"_erg_s"
            values.append(duration*(previous[field]+current[field])/2)
        previous = current
        return {k:math.fsum(v) for k,v in energy.items()}
    return add


def fallback_count(before, mode, retries, estimate):
    if before:
        if mode!="be":
            raise ValueError("Expected BE continuation")
        return before-1
    if mode=="be_fallback" and retries>=2 and estimate==0.:
        return 3
    if mode!="trbdf2":
        raise ValueError("Unexpected integration mode")
    return 0


def trial_targets(reference,rows,parts):
    """Keep one exact warm-up, then subdivide each accepted trial duration."""
    if parts not in (1,2,4):
        raise ValueError("Expected binary subdivision")
    first,anchor = reference[0]
    end,stop = reference[-1]
    table = iter(rows)
    warm = next(table,None)
    def stamp(row):
        return float(row["time_s"]),float(row["time_lo_s"])
    if (not warm or int(warm["step"])!=anchor or int(warm["goal"])!=1 or stamp(warm)!=first):
        raise ValueError("Different warm-up clock")
    schedule = [(first,anchor)]
    here = first
    for step,row in enumerate(table,anchor+1):
        dt = float(row["dt_s"])
        goal = stamp(row)
        if (int(row["step"])!=step or int(row["goal"])!=2 or not here<goal<=end
                or not 0<dt<math.inf or clock_after(here,dt)!=goal):
            raise ValueError("Unexpected trial clock")
        for _ in range(parts):
            here = clock_after(here,dt/parts)
            schedule.append((here,stop if here==end else None))
        if here!=goal:
            raise ValueError("Missed trial subdivision")
    if here!=end:
        raise ValueError("Missing trial endpoint")
    return schedule


def collapse_limit(trace,step,before,after,limits):
    """Reconstruct the next external cap, including the exact eligibility test."""
    if (int(trace["step"])!=int(step["step"]) or float(trace["before"])!=before or
            float(trace["after"])!=after):
        raise ValueError("Unmatched density prediction")
    limit = math.inf
    mid,core = float(trace["mid"]),float(trace["core"])
    if step["mode"]=="trbdf2":
        a,b,c = map(math.log,(before,mid,after))
        expected = (1-GAMMA)/3 * abs((c-b)*(1/(1-GAMMA))-(b-a)*(1/GAMMA))/limits["dterr_rtol"]
        if core!=expected:
            raise ValueError("Wrong density curvature")
        if after>before and core==float(step["err_est"]) and core>0:
            limit = max(limits["dt_min"],float(step["dt_s"])*math.sqrt(before/after)*(.9/math.sqrt(core)))
    elif not (math.isnan(core) and math.isnan(mid)):
        raise ValueError("Unexpected curvature without a TR stage")
    if float(trace["limit"])!=limit:
        raise ValueError("Wrong density cap")
    return limit


def proposal_log(trial):
    logs = [trial/name for name in ("collapse.csv","molecular.csv") if (trial/name).exists()]
    if len(logs)>1:
        raise ValueError("Multiple external timestep rules")
    return logs[0] if logs else None


def molecular_terms(x0,xg,x1,rtol):
    """Forecast for one shell, using the solver's H₂ log offset."""
    if not (0<=x0<=1 and 0<=x1<=1 and (xg is None or 0<=xg<=1)):
        raise ValueError("Invalid H₂ fraction")
    relative = (x1-x0)/(x1+.05)
    affine = .5*(relative*relative)
    if xg is None:
        # Endpoint-only screens have no TR sample to test acceleration.
        return (1-GAMMA)/3*affine/rtol,affine,None
    a,b,c = (math.log(x+.05) for x in (x0,xg,x1))
    left,right = (b-a)/GAMMA,(c-b)/(1-GAMMA)
    trend = 0.
    if (left<0 and right<left) or (left>0 and right>left):
        ratio = 1+(right-left)/(c-a)
        trend = abs(right-left)*(ratio*ratio)
    indicator = (1-GAMMA)/3*max(affine,trend)/rtol
    return indicator,affine,trend


def molecular_limit(trace,step,before,mid,after,limits):
    if int(trace["step"])!=int(step["step"]) or step["mode"]!="trbdf2":
        raise ValueError("Wrong molecular step")
    profiles = zip(before,mid,after,strict=True)
    def candidates():
        for k,values in enumerate(profiles,1):
            terms = molecular_terms(*values,limits["dterr_rtol"])
            yield (*terms,k,*values)
    peak = max(candidates(),key=lambda x:x[0])
    for key,value in zip(("indicator","affine","trend","shell","before","mid","after"),peak,strict=True):
        if float(trace[key])!=value:
            raise ValueError(f"Wrong molecular {key} at step {step['step']}")
    limit = math.inf
    if peak[0]>0:
        limit = max(limits["dt_min"],float(step["dt_s"])*(.9/math.sqrt(peak[0])))
    if float(trace["limit"])!=limit:
        raise ValueError("Wrong molecular cap")
    return limit


def samples(root,pin,series,start,stop,bins,*,prefix=False,hd=None,refine=None):
    projected = bins==0
    if projected:
        if hd or prefix or not 0<start<stop:
            raise ValueError("Expected one complete projected window")
        start -= 1
    pinned_provenance(root,pin,range(start,stop+1))
    trial = series if projected else series/f"bins-{bins}"
    base = snapshot(root,start)
    initial = root/"ck"/f"ck_{start:09d}.h5"
    config,here,original = read(initial,precise=True)
    prior = counts(initial)
    proposal = float(attributes(initial,"/meta/dt_next")[0])
    measured = vertices()
    if projected:
        reference = list(targets(root,start,stop,1))
        schedule = ([reference[0],reference[-1]] if refine is None else
                    trial_targets(reference,records(refine[0]/"sequence.csv"),refine[1]))
        left = int(attributes(initial,"/controller/be_fallback_left")[0])
    else:
        schedule = list(targets(root,start,stop,bins))
    if hd:
        evaluate = evaluator(root,*hd)
        accepted_rates = hd_integral(evaluate,original)
        reference_rates = hd_integral(evaluate,original)
        durations = []
    j = 0
    escaped,errors,rad_errors = [],[],[]
    tables = [records(trial/(name+".csv")) for name in ("sequence","radiation","cost")]
    limit = math.inf
    previous = original
    log = proposal_log(trial)
    if log:
        if not projected or refine:
            raise ValueError("Expected an independent proposal trial")
        tables.append(records(log))
    for step,(r,rad,cost,*trace) in enumerate(zip(*tables,strict=True),start+1):
        if j>=len(schedule) or int(r["goal"])!=j+1:
            raise ValueError("Wrong goal number")
        if any(int(table["step"])!=step for table in (r,rad,cost)):
            raise ValueError("Missing step")
        path = trial/f"trial-{step}.h5"
        k,t,dt,lo = clock(path,precise=True)
        cfg,epoch,s = read(path,precise=True)
        goal,ref = schedule[j]
        if (step!=k or cfg!=config or s["r"]!=original["r"] or
                epoch!=(t,lo) or epoch!=(float(r["time_s"]),float(r["time_lo_s"])) or
                epoch!=clock_after(here,dt) or not here<epoch<=goal or
                dt!=float(r["dt_s"]) or dt!=float(rad["dt_s"])):
            raise ValueError("Inconsistent clock, geometry or solver inputs")
        if (s["rho"][0],s["T"][0],s["x_chem_2"][0])!=tuple(
                float(r[key]) for key in ("centre_rho","centre_K","centre_xH2")):
            raise ValueError("Changed centre")
        after = counts(path)
        accepted,rn,re = (a-b for a,b in zip(after,prior,strict=True))
        if accepted!=1:
            raise ValueError("Unexpected controller count")
        following = float(attributes(path,"/meta/dt_next")[0])
        warmup = projected and j==0
        record = dict(r,bins=1 if warmup else bins,from_s=here[0],from_lo_s=here[1],target_s=goal[0],
                      target_lo_s=goal[1],dt_used=dt)
        splits = check_proposals([record],proposal,following,(rn,re),base.config["solver"],free=True,
                                 external_cap=limit)
        if trace:
            if log.stem=="molecular":
                # The TR scratch state retains the initial clock of the step.
                model,stamp,mid = read(trial/f"midpoint-{step}.h5",precise=True)
                if model!=config or stamp!=here or mid["r"]!=original["r"]:
                    raise ValueError("Wrong molecular midpoint")
                limit = molecular_limit(trace[0],r,previous["x_chem_2"],mid["x_chem_2"],
                                        s["x_chem_2"],base.config["solver"])
            else:
                limit = collapse_limit(trace[0],r,previous["rho"][0],s["rho"][0],base.config["solver"])
            previous = s
        prior,proposal = after,following
        if projected:
            left = fallback_count(left,r["mode"],rn,float(r["err_est"]))
            if left!=int(attributes(path,"/controller/be_fallback_left")[0]):
                raise ValueError("Different BE counter")
        if bins==1 or warmup:
            if step!=ref or epoch!=goal:
                raise ValueError("Missing single-step control")
            subprocess.run(["h5diff","-q",root/"ck"/f"ck_{step:09d}.h5",path],check=True)
        if warmup:
            here = epoch
            j += 1
            continue
        grid = profiles(base._replace(state=s))
        def sample(name):
            result = interpolate(*grid[name],measured[name])
            if result is None:
                raise ValueError("Missing ABN02 mass coordinate")
            return result
        escaped.append(float(r["escaped_erg"]))
        errors.append(abs(float(r["imbalance"])))
        rad_errors.append(float(rad["absolute_erg"]))
        if not all(math.isfinite(x) for x in (escaped[-1],errors[-1],rad_errors[-1])):
            raise ValueError("Nonfinite energy")
        reference = ref if epoch==goal else None
        extra = {}
        if hd:
            current = evaluate(s)
            durations.append(dt)
            full = accepted_rates(current,dt)
            sparse = {}
            if reference is not None:
                sparse = reference_rates(current,math.fsum(durations))
                durations.clear()
            extra = dict(hd_fit_erg=full["fit"],hd_thin_erg=full["thin"],
                         sampled_fit_erg=sparse.get("fit"),sampled_thin_erg=sparse.get("thin"))
        yield dict(bins=bins,step=step,goal=j+1,reference_step=reference,
                   split=splits,rejected_newton=rn,rejected_error=re,gmres=int(r["gmres"]),
                   time_s=t,time_lo_s=lo,year=t/YEAR,dt_s=dt,rho_c=s["rho"][0],T_c=s["T"][0],
                   xH2=s["x_chem_2"][0],xHD=s["x_chem_6"][0],
                   inner_T_K=10**sample("T_M"),inner_H2_mass_fraction=10**sample("fH2_M"),
                   inner_u_m_s=1000*sample("vr_M"),escaped_erg=math.fsum(escaped),
                   absolute_imbalance_erg=math.fsum(errors),absolute_radiation_erg=math.fsum(rad_errors),**extra)
        here = epoch
        j += int(epoch==goal)
        if prefix and j==len(schedule):
            break
    if j!=len(schedule):
        raise ValueError("Missing final target")
    pinned_provenance(root,pin,range(start,stop+1))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("root","pin","series"):
        parser.add_argument(name,type=Path)
    parser.add_argument("start",type=int)
    parser.add_argument("stop",type=int)
    parser.add_argument("counts",nargs="+",type=int)
    parser.add_argument("--prefix",action="store_true")
    parser.add_argument("--hd",nargs=2,type=Path,metavar=("CATALOG","WHEEL"))
    args = parser.parse_args()
    if args.counts!=[0] and (args.counts!=sorted(set(args.counts)) or args.counts[0]!=1):
        raise ValueError("Start with the control, then increase subdivisions")
    rows = [r for n in args.counts for r in samples(args.root,args.pin,args.series,
                                                   args.start,args.stop,n,prefix=args.prefix,hd=args.hd)]
    output = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    output.writeheader()
    output.writerows(rows)
