"""Cross-check Run 66 retry costs and central LW flux at every saved clock."""
import math
from pathlib import Path
import sys

from cloud_prefix import clock_after
from check_lw_duration import history, rows, write_rows


def audit(series, checked, faces, out, coverage=None):
    steps, restart, cost = (rows(series/name) for name in ("steps.csv", "restart.csv", "cost.csv"))
    frames = rows(checked)
    assert len(steps) > 23
    clock = (0., 0.)
    newton = errors = 0
    for k, (s, r, w, f) in enumerate(zip(steps, restart, cost, frames, strict=True), 1):
        assert all(int(x["step"]) == k for x in (s, r, w, f))
        assert all(s[x] == f[x] for x in ("time", "time_lo", "dt"))
        assert all(r[x] == f[x] for x in ("dt_next", "angular"))
        assert 0 < float(w["time"]) < math.inf
        dt = float(s["dt"])
        assert 0 < dt < math.inf
        clock = clock_after(clock, dt)
        assert clock == (float(f["time"]), float(f["time_lo"]))
        n, e = int(r["newton_rejections"]), int(r["error_rejections"])
        assert min(n, e) >= 0
        newton += n
        errors += e
        assert newton == int(f["n_reject_newton"]) and errors == int(f["n_reject_err"])
        if k > 23 and n == e == 0:
            assert dt == float(frames[k-2]["dt_next"])

    # Screen the isolated post-rejection ceiling of 5c940226. It can
    # affect the next attempt only. Never assume it would have converged.
    recovery = []
    for a, b, c in zip(frames, frames[1:], frames[2:]):
        k = int(b["step"])
        n = int(restart[k-1]["newton_rejections"])
        if n == 0:
            continue
        dt = float(b["dt"])
        assert k > 23 and int(restart[k-1]["error_rejections"]) == 0
        assert dt == float(b["dt_next"]) and 1e-4 < .90 * dt < 1e13
        recovery.append(dict(step=k, newton_retries=n, incoming_s=a["dt_next"], dt_s=dt,
                             original_s=dt, proposed_s=.90*dt, following_dt_s=c["dt"],
                             following_newton=restart[k]["newton_rejections"],
                             following_error=restart[k]["error_rejections"]))
    flux = history(faces, [], expected=len(frames),coverage=coverage)
    out.mkdir()
    write_rows(out/"history.csv", flux)
    write_rows(out/"recovery.csv", recovery)
    print(len(frames), "steps,", newton, "Newton and", errors, "error retries,",
          sum(r["opposite"] is True for r in flux), "central flux sign disagreements,",
          sum(r["opposite"] is None for r in flux), "outside the thin regime")


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) not in (5,6):
        raise SystemExit("Enable assertions and supply SERIES CHECKED FACES.gz OUT [COVERAGE]")
    audit(*map(Path, sys.argv[1:]))
