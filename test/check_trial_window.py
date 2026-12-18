"""Measure warm work and the largest resolved differences in a managed trial."""
from math import fsum, pi
from pathlib import Path
import sys

from check_managed_trial import report, step_rows
from cloud_centre import L_SUN
from cloud_common_time import bracket, clock, history, time, work
from cloud_spectrum import check, checkpoint
from compare_cloud_forces import R_SUN
from compare_cloud_states import read
from compare_projection_window import records, save


PEAK_FIELDS = ("T","rho","x_chem_2","u","F_1","T_c","L_ph","h2_escape")
PROFILE_FIELDS = ("T","rho","u","w",*(f"{group}_{g}" for group in ("x_chem","E","F")
                                     for g in range(1,7)))


def windows(states, start, end):
    """Count whole steps. Never split the work of a rejected attempt."""
    left, first, _ = bracket(states,start)
    last, right, _ = bracket(states,end)
    check(first<last,"Need at least one complete warm step")
    return (("contained",first,last),("covering",left,right))


def effort(name, run, root, start, end):
    states,log = run
    steps = list(step_rows(name,root/"pin",time(states[0]),log))
    energy = list(records(root/"pin/conservation.csv"))
    for phase,lo,hi in windows(states,start,end):
        totals = work(name,phase,states,log,lo,hi)
        block = energy[lo:hi]
        check([r["step"] for r in block]==[r["step"] for r in log[lo:hi]],"Energy mismatch")
        scale = fsum(abs(float(r[k])) for r in block for k in ("dE_tot","flux_work","src_net"))
        escape = fsum(abs(float(r["h2_escaped_erg"])) for r in block)
        check(scale>0 and escape>0,"No energy scale")
        delta = fsum(abs(float(r["h2_held_erg"])-float(r["h2_escaped_erg"])) for r in block)
        selected = steps[lo:hi]
        yield dict(**totals,begin_offset_s=float(time(states[lo])-start),
                   end_offset_s=float(time(states[hi])-end),
                   retained_solves=sum(int(s["retained_solves"]) for s in selected),
                   held_repeats_min=sum(int(s["held_repeats_min"]) for s in selected),
                   energy_fraction=fsum(abs(float(r["imbalance"])) for r in block)/scale,
                   held_fraction=delta/escape,
                   peak_closure=max(abs(float(s["h2_closure"])) for s in states[lo+1:hi+1]),
                   peak_rad=max(float(s["peak_relative"]) for s in selected))


def interpolate(states, values, target):
    i,j,w = bracket(states,target)
    a,b = values[i],values[j]
    sampled = {k:[x+float(w)*(y-x) for x,y in zip(a[k],b[k],strict=True)] for k in a}
    return sampled,(int(float(states[i]["step"])),int(float(states[j]["step"])),float(w))


def curvature(states,values,target):
    """Quadratic minus linear at a bracket, using each available outer neighbour."""
    i,j,_ = bracket(states,target)
    if i == j:
        return {}
    left,right = time(states[i]),time(states[j])
    shifts = {}
    for side,k in (("before",i-1),("after",j+1)):
        if not 0 <= k < len(states):
            continue
        # Newton divided differences using exact clock differences. The third
        # point can be on either side, even on a strongly nonuniform grid.
        other = time(states[k])
        factor = float((target-left)*(target-right)/(other-left))
        dt,span = float(right-left),float(other-right)
        shifts[side] = {
            field:[factor*((z-y)/span-(y-x)/dt)
                   for x,y,z in zip(a,values[j][field],values[k][field],strict=True)]
            for field,a in values[i].items()}
    return shifts


def face_luminosity(x,j):
    r = x["r"][j-1]
    # Match ExplorerFrame's group order, including intermediate rounding.
    flux = 0.
    for g in range(1,7):
        flux += x[f"F_{g}"][j-1]
    return 4*pi*r*r*flux/L_SUN


def same_face(faces,p,q):
    # Both ends of both brackets must select the same physical radius.
    selected = {faces[name][step] for name,pair in (("parent",p),("trial",q))
                for step in pair[:2]}
    return selected.pop() if len(selected)==1 else None


def turbulence_events(name,states,values,start,end):
    """Bracket transitions to/from zero without inferring an event time."""
    for i in range(1,len(states)):
        a,b = states[i-1:i+1]
        if time(b)<=start or time(a)>=end:
            continue
        for j,(old,new) in enumerate(zip(values[i-1]["w"],values[i]["w"],strict=True),1):
            check(min(old,new)>=0,"Negative turbulent velocity")
            if (old==0)!=(new==0):
                yield dict(path=name,face=j,left=int(float(a["step"])),right=int(float(b["step"])),
                           start_s=float(time(a)-start),end_s=float(time(b)-start),
                           w_left=old,w_right=new)


def alignment(paths, runs, start, end, photospheres,events):
    # A difference of linear interpolants is linear between successive
    # knots of the union. Its absolute maximum occurs at a knot.
    times = {start,end}
    data = {}
    grid = None
    faces = {}
    radii = {float(s["r_ph"]) for states,_ in runs.values() for s in states}
    for name,(states,_) in runs.items():
        values = {}
        faces[name] = {}
        for i,s in enumerate(states):
            if start<=time(s)<=end:
                times.add(time(s))
            _,stamp,x = read(checkpoint(paths[name],int(float(s["step"]))),precise=True)
            if grid is None:
                grid = x["r"]
                indices = {r/R_SUN:j for j,r in enumerate(grid,1) if r/R_SUN in radii}
                check(indices.keys()==radii,"Unresolved photosphere radius")
            check(stamp==clock(s) and x["r"]==grid and x["T"][0]==float(s["T_c"]),
                  "Clock, grid or temperature mismatch")
            values[i] = {k:x[k] for k in PROFILE_FIELDS}
            for k in ("T_c","h2_escape"):
                values[i][k] = [float(s[k])]
            step = int(float(s["step"]))
            j = indices[float(s["r_ph"])]
            faces[name][step] = j
            light = {f"L_face_{k}":face_luminosity(x,k) for k in indices.values()}
            check(light[f"L_face_{j}"]==float(s["L_ph"]),f"Wrong luminosity at {name} {step}")
            values[i].update({k:[v] for k,v in light.items()})
            photospheres.append(dict(path=name,step=step,elapsed_s=float(time(s)-start),
                                     face=j,r_ph=s["r_ph"],L_ph=s["L_ph"],**light))
        data[name] = values
        events.extend(turbulence_events(name,states,values,start,end))
    for target in sorted(times):
        (a,p),(b,q) = [interpolate(runs[n][0],data[n],target) for n in ("parent","trial")]
        check(p[0]==p[1] or q[0]==q[1],"Expected at least one native clock")
        exact = "both" if p[0]==p[1] and q[0]==q[1] else "parent" if p[0]==p[1] else "trial"
        other = "parent" if exact=="trial" else "trial"
        shifts = curvature(runs[other][0],data[other],target)
        face = same_face(faces,p,q)
        for k in a:
            diff = [y-x for x,y in zip(a[k],b[k],strict=True)]
            i = max(range(len(diff)),key=lambda j:abs(diff[j]))
            row = dict(field=k,index=i+1,elapsed_s=float(target-start),
                       parent=a[k][i],trial=b[k][i],delta=diff[i],
                       parent_left=p[0],parent_right=p[1],parent_weight=p[2],
                       trial_left=q[0],trial_right=q[1],trial_weight=q[2],knots=len(times))
            # Compare both signs at the original extremum, and search the
            # entire grid again because the extremum can move.
            for side in ("before","after"):
                gap = None
                if side in shifts:
                    sign = -1 if other=="parent" else 1
                    gap = [d+sign*z for d,z in zip(diff,shifts[side][k],strict=True)]
                row[side+"_delta"] = gap[i] if gap else None
                row[side+"_max"] = max(map(abs,gap)) if gap else None
            yield dict(**row,exact=exact,parent_max=max(map(abs,a[k])))
            if face is not None and k==f"L_face_{face}":
                yield dict(row,field="L_ph",exact=exact,parent_max=abs(a[k][0]))


def peaks(rows):
    """Keep the original eight-field table comparable with the first window."""
    best = {}
    for row in rows:
        k = row["field"]
        if k not in best or abs(row["delta"])>abs(best[k]["delta"]):
            best[k] = row
    columns = ("field","index","elapsed_s","parent","trial","delta","parent_left",
               "parent_right","parent_weight","trial_left","trial_right","trial_weight","knots")
    for name in PEAK_FIELDS:
        if name in best:
            yield {key:best[name][key] for key in columns}


def compare(root,out,after,ledgers=False):
    if ledgers:
        out.mkdir()
    else:
        report(root,out)
    paths = {name:root/name for name in ("parent","trial")}
    runs = {n:history(p/"pin") for n,p in paths.items()}
    check(time(runs["parent"][0][0])==time(runs["trial"][0][0]),"Different initial clocks")
    stamps = {int(float(s["step"])):time(s) for s in runs["trial"][0]}
    check(after in stamps,"Missing warm start")
    start,end = stamps[after],min(time(s[-1]) for s,c in runs.values())
    save(out/"warm.csv",(r for n,run in runs.items()
                         for r in effort(n,run,paths[n],start,end)))
    if not ledgers:
        photospheres,events = [],[]
        aligned = list(alignment(paths,runs,start,end,photospheres,events))
        if events:
            save(out/"turbulence.csv",events)
        save(out/"photospheres.csv",photospheres)
        save(out/"alignment.csv",aligned)
        save(out/"peaks.csv",peaks(aligned))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<4 or sys.argv[4:] not in ([],["--ledgers"]):
        raise SystemExit("Expected COMPARE NEW_DIRECTORY LAST_COLD_TRIAL_STEP [--ledgers]")
    compare(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]),bool(sys.argv[4:]))
