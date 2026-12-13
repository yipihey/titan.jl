"""Test both first-face momentum stages against their residuals and saved endpoints.

python3 -B test/check_cloud_momentum.py RUN REPLAY_DIR [REPLAY_DIR ...]
One row per accepted TR-BDF2 substep. All accelerations in the summary
use the final dual mass, including both terms in the quadrature.
"""
import csv
import math
from pathlib import Path
import struct
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_acoustics import dual_mass
from cloud_prefix import clock
from compare_cloud_forces import snapshot
from force_window import TERMS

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


def check(root, directory):
    steps, points = (records(directory/name) for name in ("substeps.csv", "momentum.csv"))
    if not steps or len(points) != 2*len(steps) or steps[0]["bins"] != "1":
        raise ValueError("Expected a complete replay starting at one interval")
    k = int(steps[0]["step"])
    before, after = (snapshot(root, i) for i in (k-1, k))
    if before.config != after.config or before.config["hydro"]["hydrostatic"]:
        raise ValueError("Expected unchanged dynamic configuration")
    keys = ("step","bins","bin","from_s","time_s","dt_used")
    bins = 0
    for i, step in enumerate(steps):
        a, b = points[2*i:2*i+2]
        if (int(step["step"]) != k or step["mode"] != "trbdf2" or
                (a["point"], b["point"]) != ("midpoint", "endpoint") or
                any(a[key] != step[key] or b[key] != step[key] for key in keys)):
            raise ValueError("Different solver and stage histories")
        tr, end = ({key:float(x) for key,x in row.items() if key not in (*keys, "point")}
                   for row in (a,b))
        n = int(step["bins"])
        if n != bins:
            if n <= bins or (bins and time != after.time):
                raise ValueError("Incomplete interval")
            bins, time = n, before.time
            state = dual_mass(before.state), before.state["u"][1]
        dt = float(step["dt_used"])
        if (state != (tr["old_g"], tr["old_u"]) or float(step["from_s"]) != time or
                not time < time+dt <= after.time or time+dt != float(step["time_s"])):
            raise ValueError("Discontinuous clock or face state")
        time += dt
        state = end["new_g"], end["new_u"]
        if i == 0:
            if (clock(root/"ck"/f"ck_{k:09d}.h5") != (k, time, dt) or
                    state != (dual_mass(after.state), after.state["u"][1])):
                raise ValueError("Different reference checkpoint")
            for key in FORCES:
                if struct.pack("<f", end[key]) != struct.pack("<f",after.frame["mom_"+key][0]):
                    raise ValueError("Different endpoint "+key)
        yield {**{key:step[key] for key in keys}, **balance(tr,end,dt)}
    if time != after.time:
        raise ValueError("Incomplete final interval")


if __name__ == "__main__":
    root, directory, *more = map(Path, sys.argv[1:])
    rows = [r for d in (directory,*more) for r in check(root,d)]
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
