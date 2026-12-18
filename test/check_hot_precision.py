"""Audit short offline replays of Run 98 steps 1043 and 1049."""
from pathlib import Path
import sys

from check_compensated_exchange import check_control, radiation, verify
from check_growth_window import trajectory
from check_hot_recovery import audit, reference
from check_thermal_grid import lw_history, profiles
from cloud_spectrum import checkpoint
from compare_cloud_states import verify_same_start
from compare_projection_window import save, summary


def single(data, out, window):
    root = data / "cloud"
    prev, step, _ = reference(root, window=window)
    n = window[2]
    trial = data / "precision"
    initial = trial / "initial.h5"
    verify_same_start(checkpoint(root, n), initial, compensated_exchange=True)
    out.mkdir()
    work, budgets, exposure, ends = [], [], [], []
    for name in ("baseline", "compensated"):
        folder = trial / name
        anchor = None if name == "baseline" else initial
        steps, end = trajectory(root, folder, n, prev, [step], anchor=anchor)
        if anchor is None:
            check_control(root, folder, steps, [step])
        row = summary(name, steps)
        del row["wall_s"]
        work.append(dict(row, thermal_trials=sum(int(r["thermal_trials"]) for r in steps),
                         thermal_accepted=sum(int(r["thermal_accepted"]) for r in steps)))
        ends.append(end)
        budgets.extend(radiation(steps, folder))
        exposure.extend(lw_history(root, name, steps, folder, start=anchor or checkpoint(root, n)))
    save(out / "work.csv", work)
    save(out / "profiles.csv", profiles(*ends, compensated_exchange=True))
    save(out / "radiation.csv", budgets)
    save(out / "exposure.csv", exposure)


def report(root, out):
    out.mkdir()
    for name, window in (("window", (1041, 1044, 1042)), ("slow", (1047, 1049, 1048))):
        data = root / name
        target = out / name
        retry = name == "window"
        rows = list(audit(data, source="cloud", window=window, retry=retry))
        if retry:
            verify(data, target, "precision", data / "cloud", window)
        else:
            single(data, target, window)
        save(target / "audit.csv", rows)
        # Count only first proposals, excluding fallbacks for the same call.
        failed = [r for r in rows if r["with_ir"] == "true" and r["reason"] == "gas"
                  and (not retry or r["stage"] == "failed_TR")]
        print(name, len(failed), "failed gas checks")
        for g in range(1, 7):
            print(g, sum(r["largest_group"] == g for r in failed), "largest,",
                  sum(r[f"without_{g}"] > 1 for r in failed), "still fail without group")


if __name__ == "__main__":
    report(*map(Path, sys.argv[1:]))
