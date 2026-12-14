"""Audit isolated TR midpoint retries against the original clocks and independent subdivisions."""
import csv
import math
from pathlib import Path
import subprocess
import sys

from check_radiation_trace import GAMMA, read, rows


def peak_state(path, shell, group):
    _, clock, data = read(path, precise=True)
    k = shell-1
    # Velocity at the outer face of the selected zone, positive outward.
    return clock, (data["T"][k], data["u"][shell], data[f"E_{group}"][k])


def check(root, record, run, step):
    def original(name):
        row, = (r for r in rows(record/name) if r["step"] == step)
        return row

    trial = root/"retry"/step
    ref = original("solver.csv")
    initial = original("radiation_budget.csv")
    attempts = rows(trial/"attempts.csv")
    accepted = rows(trial/"substeps.csv")
    budget = rows(trial/"radiation.csv")
    result, = rows(trial/"resolution.csv")
    assert result["step"] == step and len(accepted) == int(result["accepted"]) == len(budget)
    assert all(result[k] == ref[k] for k in ("time_s", "time_lo_s"))
    assert float(attempts[0]["tr_dt"]) == GAMMA * float(ref["dt_s"])
    passed = []
    for a in attempts:
        ratio = float(a["fraction"])
        assert math.isfinite(ratio) and ratio == float(a["erg"])/float(a["acoustic"])
        assert a["retry"] == str(ratio > float(a["limit"])).lower()
        if a["retry"] == "false":
            passed.append(a)
    rejected = len(attempts) - len(passed)
    assert rejected == sum(int(s["rejected_newton"]) for s in accepted)
    for a, s, b in zip(passed, accepted, budget, strict=True):
        assert s["mode"] == "trbdf2" and s["step"] == b["reference"] == step
        assert float(a["tr_dt"]) == GAMMA * float(s["dt_used"]) == GAMMA * float(b["dt_s"])
        assert float(b["absolute_erg"]) >= abs(float(b["signed_erg"]))
    if not rejected:
        assert len(accepted) == 1
        assert all(initial[k] == budget[0][k] for k in initial)
        target = run/"ck"/f"ck_{int(step):09d}.h5"
        match = "original"
    else:
        manual = root/("ref"+step)
        count = len(accepted)
        control = [r for r in rows(manual/"radiation.csv") if int(r["bins"]) == count]
        for a, b in zip(budget, control, strict=True):
            assert all(a[k] == b[k] for k in a if k not in ("bin","bins"))
        target = manual/f"bins-{count}.h5"
        match = f"manual-{count}"
    # Rejection counters can differ. Compare every physical field including IR history.
    subprocess.run(["h5diff", "-q", target, trial/"bins-1.h5", "/state", "/state"], check=True)
    local = {}
    if rejected:
        for n in (1, 2, 4):
            clock, values = peak_state(manual/f"bins-{n}.h5", int(attempts[0]["shell"]), int(attempts[0]["group"]))
            assert clock == (float(ref["time_s"]), float(ref["time_lo_s"]))
            for name, value in zip(("T_K", "u_cm_s", "E_erg_cm3"), values, strict=True):
                local[f"local_{name}_{n}"] = value
    return dict(step=step, match=match, rejected=rejected, accepted=len(accepted),
                first_shell=attempts[0]["shell"], first_group=attempts[0]["group"],
                first_fraction=attempts[0]["fraction"], limit=attempts[0]["limit"],
                max_passing=max(float(r["fraction"]) for r in passed),
                original_gmres=ref["gmres"], trial_gmres=sum(int(r["gmres"]) for r in accepted),
                original_erg=initial["absolute_erg"],
                retry_erg=math.fsum(float(r["absolute_erg"]) for r in budget),
                **{k: result[k] for k in ("T","rho","escaped_erg","imbalance_erg","delta_rho_max","delta_T_max")},
                **local)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    results = [check(*map(Path, sys.argv[1:4]), step) for step in sys.argv[4:]]
    columns = dict.fromkeys(key for r in results for key in r)
    writer = csv.DictWriter(sys.stdout, columns, lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
