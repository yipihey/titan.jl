"""Validate the replay clocks, work and fields at the last original TR-BDF2 time."""
from pathlib import Path
import sys

from check_growth_window import trajectory
from cloud_prefix import clock, clock_after, pinned_provenance
from compare_cloud_states import compare, read
from compare_projection_window import reference_window, save, summary
from refinement_cost import stamp


def describe(name, path):
    _, _, data = read(path, precise=True)
    t = data["T"]
    return dict(case=name, centre_K=t[0], peak_K=max(t), above_2000=sum(x > 2000 for x in t),
                centre_rho=data["rho"][0], centre_H2=data["x_chem_2"][0],
                centre_HD=data["x_chem_6"][0])


def check(root, trial, out, *, match_only=False):
    if not __debug__:
        raise ValueError("Assertions required for trajectory checks")
    pin = root/"pin"
    pinned_provenance(root, pin/"prefix.sha256", range(422,452))
    def ck(step):
        return root/"ck"/f"ck_{step:09d}.h5"
    _, t, _, lo = clock(ck(422), precise=True)
    original = reference_window(pin,422,451,slice_clock=(t,lo))
    start = dict(time_s=t, time_lo_s=lo)
    last = stamp(original[-1],"time")
    extension = clock_after(last, clock(ck(436),precise=True)[2])
    # trajectory needs only the last clock for a prescribed sequence.
    goals = [last] if match_only else [last,extension]
    target = dict(time_s=goals[-1][0], time_lo_s=goals[-1][1])
    log, end = trajectory(root, trial, 422, start, [target], targets=goals)
    shared = [r for r in log if r["goal"]=="1"]
    extra = [r for r in log if r["goal"]=="2"]
    match = trial/f'trial-{shared[-1]["step"]}.h5'
    assert stamp(shared[-1],"time")==last
    results = [summary("original", original), summary("intersection", shared)]
    if not match_only:
        results.append(summary("extension", extra))
    assert results[0]["duration_s"]==results[1]["duration_s"]
    states = [describe(name,path) for name,path in (("initial",ck(422)),("original",ck(451)),
                                                   ("intersection",match))]
    if not match_only:
        states.append(describe("extension",end))
    assert states[0]["peak_K"] < 1862.606660650243 and states[-1]["centre_K"] > 2000
    out.mkdir()
    save(out/"work.csv", results)
    save(out/"states.csv", states)
    save(out/"profiles.csv", compare(ck(451),match))
    return log,match,end


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
