"""Rebuild the LW angular source audit from recorded stage and probe data."""
import csv
import math
from pathlib import Path
import sys
from types import SimpleNamespace

from check_stream_lw_blocks import check, rows as csv_rows

C = 2.99792458e10
FOUR_PI = 4 * math.pi
EPS = sys.float_info.epsilon


def read(path, **filters):
    with path.open() as f:
        for row in csv.DictReader(f):
            if all(row[k] == str(v) for k, v in filters.items()):
                yield SimpleNamespace(**{k: v if k in ("status", "lagged") or
                                         (k == "start" and "iter" in row) else float(v)
                                         for k, v in row.items()})


def close(a, b, scale=0):
    # Allow rounding in density, geometric factors and cancellation in q.
    assert all(map(math.isfinite, (a, b, scale)))
    assert abs(a - b) <= 32 * EPS * max(abs(a), abs(b), scale), (a, b, scale)


def validate_trial(path, history, *, predicted=False, stopped=None):
    checks = csv_rows(path / "verification.csv")
    _, first, _ = check(path, None, 1e-6, "Val{:response}()")
    if stopped is not None:
        step,solve,status = stopped
        key = next(reversed(first))
        assert key[:2] == (str(step),str(solve)) and status in ("budget","infeasible_direction")
        assert first.pop(key)["status"] == status
    counts = {}
    updates = 0
    for r in checks:
        solve = r["solve"]
        counts[solve] = count = counts.get(solve, 0) + 1
        folder = path if count == 1 else path / f"repeat-{solve}-{count}"
        if count == 1:
            last = first
        else:
            _, last, _ = check(folder, None, 1e-6, "Val{:response}()")
        start = "midpoint" if not predicted and count == 1 and float(r["theta"]) == 1 else "recorded"
        candidate = last[r["step"], solve, start]
        assert candidate["status"] == "resolved"
        updates += int(candidate["iter"])
        _, verified, _ = check(folder / f"check-{solve}", None, 1e-6, "Val{:response}()", budget=0)
        after = verified[r["step"], solve, "recorded"]
        assert after["status"] == r["status"]
        # In these replays only the proposed update still fails after a gas solve.
        assert int(after["failures"]) == 0
        assert max(float(after[k]) for k in ("energy", "flux", "gap")) <= 1e-6
        assert (float(after["delta"]) > 1e-6) == (r["status"] == "budget")
        cells = csv_rows(folder / f"check-{solve}" / "shells.csv")
        change, zone = max((abs(float(c["trial_E"]) / float(c["E"]) - 1), int(c["k"]))
                           for c in cells)
        assert change <= float(after["delta"]) + 4 * EPS * max(1, change)
        history.append(dict(step=r["step"], solve=solve, recheck=count,
                            corrections=candidate["iter"], trueres=r["trueres"],
                            gap=after["gap"], delta=after["delta"], energy_delta=change,
                            zone=zone, status=r["status"]))
    assert len(first) == len(counts)
    return len(checks), updates


def terminal(path, **filters):
    last = list(read(path / "block.csv", **filters))[-1]
    if last.status == "resolved":
        assert last.negative == last.failures == 0
        assert max(last.gap, last.energy, last.flux, last.delta) <= 1e-6
    else:
        assert last.status == "budget" and last.iter == 8 and last.delta > 1e-6
    return last, list(read(path / "shells.csv", iter=int(last.iter), **filters))


def audit(root, trace, step, solve):
    base, alt = root / "baseline", root / "moment"
    sample = dict(step=step, solve=solve)
    rows = list(read(trace / str(step) / "lw.csv", **sample))
    data = list(read(base / "balance.csv", **sample))
    initial = read(alt / "initial.csv", **sample)
    final = read(alt / "final.csv", **sample)
    result, shell = terminal(alt / f"{step}-{solve}", **sample)
    check(alt / f"{step}-{solve}", None, 1e-6, "false")
    assert len(data) == 100 and result.status == ("budget" if step == 67 else "resolved")
    tr = rows[0].theta == 0.5
    if tr:
        endpoints = list(read(base / "endpoints.csv", **sample))
        original, shifted = terminal(base / str(step), **sample)
        check(base / str(step), None, 1e-6, "Val{:response}()")
        assert original.status == "resolved" and len(endpoints) == len(shifted) == 100
        assert [x.k for x in endpoints if x.E <= 0] == ([1] if step == 93 else [])
        if step == 67:
            _, split = terminal(root.parent / "split", **sample, start="recorded")
            assert len(split) == 100
    residual = 0
    for k, (r, a, i, f, s) in enumerate(zip(rows, data, initial, final, shell, strict=True), 1):
        assert k == r.k == a.k == i.i == f.i == s.k
        assert r.theta == a.theta and r.volume == a.volume
        assert a.E == r.stage_E == i.E and a.h == r.h and a.line == r.line_source
        assert a.extinction > 0 and a.norm > 0 and a.line > 0
        rho = r.mass / r.volume
        close(r.area, FOUR_PI * a.r**2)
        close(a.absorption, rho * r.opacity)
        close(a.emission, rho * r.emissivity)
        close(FOUR_PI * a.norm * a.source, a.emission + a.scattering)
        loss = C * a.absorption * a.E
        close(a.material, a.emission + a.line - loss, loss)
        close(a.extinction * (FOUR_PI * a.balanced - C * a.E), a.material,
              a.extinction * C * a.E)
        assert i.h == a.consistent and i.S == a.balanced > 0
        for prefix in ("", "plus_", "consistent_"):
            h = getattr(a, prefix + "chord")
            assert abs(h) <= 1
            field = prefix or "angular_"
            close(h, getattr(a, field + "F") / (C * getattr(a, field + "E")))
        if tr:
            p, u = endpoints[k-1], shifted[k-1]
            assert p.k == u.k == k and p.dt == r.dt and p.volume == r.volume
            assert p.recorded == r.E and p.before == r.energy and p.after == u.energy
            close(p.start * r.volume, r.old_erg)
            close(2 * p.mean, p.start + p.E, p.start)
            assert p.E == u.E - (p.start if k < 100 else 0) and p.flux == u.F
            scale = abs(p.before) + (p.recorded + p.start) * p.volume / p.dt
            residual = max(residual, p.change / scale)
            assert residual <= 32 * EPS
            if step == 67:
                # Both independently converged to the same root at the solve tolerance.
                assert math.isclose(split[k-1].E, p.E, rel_tol=1e-6)
        assert f.status == result.status and f.F == s.F
        assert f.E == s.E - (p.start if tr and k < 100 else 0)
        if result.status == "resolved":
            assert f.E > 0

    thin = [a for a, r in zip(data, rows) if r.tie == 1 and r.k < 100]
    power = math.fsum(a.material * a.volume for a in data)

    def implied(source):
        return math.fsum(a.volume * a.extinction * (FOUR_PI * source(a) - C * a.E)
                         for a in data) / power

    return dict(step=step, solve=solve, theta=rows[0].theta, material_erg_s=power,
                formal_ratio=implied(lambda a: a.source),
                plus_ratio=implied(lambda a: a.source + a.line / (FOUR_PI * a.norm)),
                matched_ratio=implied(lambda a: a.balanced),
                chord_erg_s=rows[-1].area * data[-1].consistent_F,
                thin=len(thin), reversed=sum(a.h * a.consistent < 0 for a in thin),
                peak_dh=max(abs(a.h - a.consistent) for a in thin),
                quadrature=max(abs(a.consistent_chord - a.consistent_coarse) for a in data),
                chord_difference=max(abs(a.consistent - a.consistent_chord) for a in data),
                storage_error=residual if tr else "", status=result.status)


def write_rows(path, data):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=data[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 4:
        raise SystemExit("Enable assertions and supply MOMENTS TRACE OUTPUT_DIRECTORY")
    root, trace, output = map(Path, sys.argv[1:])
    history = []
    assert validate_trial(root / "coupled93", history) == (11, 22)
    assert all(r["zone"] == 1 and r["status"] == "budget" for r in history)
    assert validate_trial(root / "iter127", history) == (29, 36)
    assert sum(r["status"] == "budget" for r in history) == 36
    _, failed, _ = check(root / "iter93", None, 1e-6, "Val{:response}()")
    assert failed["93", "1", "recorded"]["status"] == "infeasible_direction"
    summary = [audit(root, trace, step, solve) for step, solve in
               [(67, 1), (67, 2), (93, 2), (93, 4)]]
    output.mkdir()
    write_rows(output / "summary.csv", summary)
    write_rows(output / "joint.csv", history)
