"""Test both momentum stages at the selected face against residuals and saved endpoints.

python3 -B test/check_cloud_momentum.py RUN REPLAY_DIR [REPLAY_DIR ...]
python3 -B test/check_cloud_momentum.py --velocity RUN VELOCITY_CSV
python3 -B test/check_cloud_momentum.py --intervals [--window-s SECONDS] RUN REPLAY_DIR
One row per accepted TR-BDF2 substep. All accelerations in the summary
use the final dual mass, including both terms in the quadrature.
"""
import argparse
import csv
from itertools import groupby
import math
from pathlib import Path
import struct
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_acoustics import dual_mass
from cloud_prefix import clock
from compare_cloud_forces import snapshot
from compare_cloud_states import checkpoint_config, read
from force_window import TERMS
from refinement_cost import advanced, cost, interval_end, stamp

GAMMA = 2 - math.sqrt(2)
B = (1-GAMMA)**2 / (GAMMA*(2-GAMMA))
C = (1-GAMMA) / (2-GAMMA)
FORCES = TERMS[:-1]


def momentum(row, prefix):
    return row[prefix+"_g"]*row[prefix+"_u"]


def stage(row, dt):
    if (not all(map(math.isfinite, row.values())) or not 0 < dt < math.inf
            or min(row["eval_g"], row["new_g"], row["old_g"]) <= 0):
        raise ValueError("Invalid stage")
    mean = (momentum(row, "new") - momentum(row, "old")) / dt / row["eval_g"]
    terms = [row[k] for k in FORCES]
    # The diagnostic reports -R/M, so the row is sum(a) - mean = excess.
    # Compare two ways of summing the same terms. At most five sequential
    # additions in the residual, one mass division on each path and one
    # rounding of fsum. Allow a full spacing per operation on the 1-norm.
    values = [*terms, -mean, -row["excess_accel"]]
    if abs(math.fsum(values)) > (len(FORCES)+3)*math.ulp(math.fsum(map(abs, values))):
        raise ValueError("Force sum does not reproduce stage residual")
    return math.fsum(terms)


def balance(tr, end, dt):
    start, mid = momentum(tr, "old"), momentum(tr, "new")
    first, last = stage(tr, GAMMA*dt), stage(end, C*dt)
    if end["old_u"] != (mid+B*(mid-start))/end["old_g"] or end["eval_g"] != end["new_g"]:
        raise ValueError("Inconsistent BDF2 momentum history")
    # The midpoint averages the two shell masses before taking the
    # dual average. Reversing the two averages can round twice per path.
    expected = (tr["old_g"] + tr["new_g"])/2
    if abs(tr["eval_g"]-expected) > 4*math.ulp(expected):
        raise ValueError("Inconsistent midpoint dual mass")
    left = GAMMA*(1+B)*tr["eval_g"]/end["new_g"]
    def mean(k):
        return left*tr[k]+C*end[k]
    forces = {k:mean(k) for k in FORCES}
    change = (momentum(end, "new")-start)/dt/end["new_g"]
    total = math.fsum(forces.values())
    return dict(mid_accel=first,end_accel=last,**forces,force_mean=total,
                momentum_mean=change,force_minus_change=total-change,
                residual_mean=mean("excess_accel"),
                accounting_error=total-change-mean("excess_accel"))


def records(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def check_velocity(root, path):
    """Check instantaneous velocity rates at the face, independent of the stage check."""
    rows = records(path)
    if not rows:
        raise ValueError("Empty velocity history")
    first, face = int(rows[0]["step"]), int(rows[0]["face"])
    for i, row in enumerate(rows,first):
        if int(row["step"])!=i or int(row["face"])!=face:
            raise ValueError("Missing step or changed face")
        s = snapshot(root,i)
        r = {k:float(v) for k,v in row.items()}
        if (not all(map(math.isfinite,r.values())) or r["time_s"]!=s.time or
                r["dual_g"]!=dual_mass(s.state,face) or r["radius_cm"]!=s.state["r"][face]
                or r["u_cm_s"]!=s.state["u"][face]):
            raise ValueError("Inconsistent face state")
        for k,field in (("gravity","gravity"),("pressure","pressure"),("momentum_per_mass","net")):
            if struct.pack("<f", r[k]) != struct.pack("<f",s.frame["mom_"+field][face-1]):
                raise ValueError("Different endpoint "+field)
        term = -r["u_cm_s"]*r["dual_g_s"]/r["dual_g"]
        if (term!=r["mass_term"] or r["du_dt"]!=r["momentum_per_mass"]+term or
                r["du_dt_separate"]!=r["du_dt"]+(r["pressure_separate"]-r["pressure"])):
            raise ValueError("Inconsistent velocity correction")
    return len(rows)


def check(root, directory, *, states=False, window_s=None, initial_root=None):
    steps, points = (records(directory/name) for name in ("substeps.csv", "momentum.csv"))
    if not steps or len(points) != 2*len(steps) or steps[0]["bins"] != "1":
        raise ValueError("Expected a complete replay starting at one interval")
    k = int(steps[0]["step"])
    before, after = (snapshot(root, i, initial_root=initial_root) for i in (k-1, k))
    if before.config != after.config or before.config["hydro"]["hydrostatic"]:
        raise ValueError("Expected unchanged dynamic configuration")
    face = int(points[0].get("face",1))
    if not 1 <= face < len(before.mass) or any(int(p.get("face",1))!=face for p in points):
        raise ValueError("Expected the same interior face throughout")
    precise = "time_lo_s" in steps[0]
    free = precise and window_s is None and float(steps[0]["cap_s"])==math.inf
    stop = (interval_end(before.time,after.time,window_s),after.time_lo if window_s is None else 0.)
    if window_s is not None:
        reference, = check(root,directory/"reference",initial_root=initial_root)
        if int(reference["step"]) != k or reference.get("face",1) != face:
            raise ValueError("Reference replay differs in step or face")
        if read(directory/"reference"/"bins-1.h5") != read(root/"ck"/f"ck_{k:09d}.h5"):
            raise ValueError("Reference replay differs from saved fields")
    keys = ("step","bins","bin","from_s","time_s","dt_used")
    bins = 0
    for i, step in enumerate(steps):
        a, b = points[2*i:2*i+2]
        if (int(step["step"]) != k or step["mode"] != "trbdf2" or
                (a["point"], b["point"]) != ("midpoint", "endpoint") or
                any(a[key] != step[key] or b[key] != step[key] for key in keys)):
            raise ValueError("Different solver and stage histories")
        tr, end = ({key:float(x) for key,x in row.items() if key not in (*keys, "point", "face")}
                   for row in (a,b))
        n = int(step["bins"])
        if n != bins:
            if n <= bins or (bins and time != stop):
                raise ValueError("Incomplete interval")
            bins, time = n, (before.time,before.time_lo)
            state = dual_mass(before.state,face), before.state["u"][face]
        dt = float(step["dt_used"])
        new_time = advanced(time,dt,precise=precise,landing=None if free else stamp(step,"target"))
        if (state != (tr["old_g"], tr["old_u"]) or stamp(step,"from") != time or
                not time < new_time <= stop or new_time != stamp(step,"time")):
            raise ValueError("Discontinuous clock or face state")
        time = new_time
        state = end["new_g"], end["new_u"]
        if i == 0 and window_s is None:
            if (clock(root/"ck"/f"ck_{k:09d}.h5") != (k, time[0], dt) or time!=stop or
                    state != (dual_mass(after.state,face), after.state["u"][face])):
                raise ValueError("Different reference checkpoint")
            for key in FORCES:
                if struct.pack("<f", end[key]) != struct.pack("<f",after.frame["mom_"+key][face-1]):
                    raise ValueError("Different endpoint "+key)
        result = {**{key:step[key] for key in keys}, **balance(tr,end,dt)}
        if precise:
            result.update(from_lo_s=step["from_lo_s"],time_lo_s=step["time_lo_s"])
        if states:
            result.update(old_g=tr["old_g"],old_u=tr["old_u"],new_g=end["new_g"],new_u=end["new_u"])
            result["absolute_residual"] = absolute_residual(tr,end)
        if face != 1:
            result["face"] = face
        yield result
    if time != stop:
        raise ValueError("Incomplete final interval")


def absolute_residual(tr,end):
    """Mean absolute stage excess, before cancellation in the impulse."""
    return (GAMMA*(1+B)*tr["eval_g"]*abs(tr["excess_accel"])/end["new_g"]
            + C*abs(end["excess_accel"]))


def interval_balance(rows):
    """Integrate momentum before dividing by the final mass and duration."""
    a,b = rows[0],rows[-1]
    dt = math.fsum(float(r["dt_used"]) for r in rows)
    scale = b["new_g"]*dt
    def integrate(key):
        # balance() normalizes each substep by its own final mass.
        return math.fsum(r[key]*r["new_g"]*float(r["dt_used"]) for r in rows)/scale
    delta = (momentum(b,"new")-momentum(a,"old"))/scale
    mass_term = (a["old_g"]-b["new_g"])*a["old_u"]/scale
    change = (b["new_u"]-a["old_u"])/dt
    force, residual = integrate("force_mean"),integrate("residual_mean")
    return dict(duration_s=dt,initial_u=a["old_u"],final_u=b["new_u"],
                final_mass_g=b["new_g"],**{k:integrate(k) for k in FORCES},
                force_mean=force,momentum_mean=delta,residual_mean=residual,
                absolute_residual=integrate("absolute_residual"),
                mass_term=mass_term,du_dt=change,
                accounting_error=math.fsum((force,-residual,mass_term,-change)))


def intervals(root,directory,*,window_s=None):
    groups = groupby(check(root,directory,states=True,window_s=window_s),lambda r:int(r["bins"]))
    for (n,items),totals in zip(groups,cost(root,directory,window_s=window_s),strict=True):
        rows = list(items)
        face = rows[0].get("face",1)
        if n!=totals["bins"] or len(rows)!=totals["accepted"]:
            raise ValueError("Inconsistent controller and momentum history")
        cfg,time,state = read(directory/f"bins-{n}.h5",precise=True)
        if window_s is not None:
            before = snapshot(root,totals["step"]-1)
            if checkpoint_config(cfg) != before.config or state["r"] != before.state["r"]:
                raise ValueError("Refined configuration or grid changed")
        last = rows[-1]
        if (time!=stamp(last,"time") or last["new_g"]!=dual_mass(state,face) or
                last["new_u"]!=state["u"][face]):
            raise ValueError("Refined checkpoint and final momentum state differ")
        yield dict(step=totals["step"],face=face,bins=n,accepted=len(rows),
                   **interval_balance(rows))


if __name__ == "__main__":
    if sys.argv[1:2]==["--velocity"]:
        print("Verified velocity endpoints",check_velocity(*map(Path,sys.argv[2:])))
        sys.exit(0)
    if sys.argv[1:2]==["--intervals"]:
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("--window-s",type=float)
        parser.add_argument("root",type=Path)
        parser.add_argument("directory",type=Path)
        args = parser.parse_args(sys.argv[2:])
        rows = list(intervals(args.root,args.directory,window_s=args.window_s))
    else:
        root, directory, *more = map(Path, sys.argv[1:])
        rows = [r for d in (directory,*more) for r in check(root,d)]
    if len({row.get("face",1) for row in rows})!=1:
        raise ValueError("Cannot combine replays at different faces")
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
