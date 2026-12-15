"""Which clean Run 66 growth proposals must shrink under 5c940226?"""
from pathlib import Path
import sys
import tomllib

from check_step_growth import growth_caps, rows
from check_radiation_trace import save


def candidates(total, transfers, budget):
    # Every retained stage needs an initial field and a final check.
    # A failed shared endpoint also has an initial field and one more
    # request for each successful material solve. Its last solve can
    # fail without a transfer. The published count includes discarded
    # iterations, whereas the controller uses only retained stages.
    assert transfers >= 4 and 2 <= total <= (transfers-2)*budget
    low = (total+1)//2
    if transfers > 4:
        # Reuse requires at most ten iterations in the first stage.
        lost = (transfers-4)*budget
        low = min(low, max(1, (total-lost+1)//2, total-lost-10))
    return range(low, total)


def screen(series, config, prescribed):
    cfg = tomllib.loads(config.read_text())
    solver, physics = cfg["solver"], cfg["microphysics"]
    # The per-row attribution uses this run's 43-equation layout.
    assert cfg["radiation"]["enabled"] and cfg["radiation"]["ngroups"] == 6
    assert physics["kinetics"] == "primordial_coupled" and physics["include_deuterium"]
    assert physics["include_nucnet"] and cfg["convection"]["enabled"]
    steps, restart = (rows(series/name) for name in ("steps.csv", "restart.csv"))
    for k, (a, b) in enumerate(zip(steps, restart, strict=True), 1):
        assert int(a["step"]) == int(b["step"]) == k
        if k <= prescribed or k == len(steps):
            continue
        dt, outgoing = float(a["dt"]), float(b["dt_next"])
        if int(b["newton_rejections"]) or int(b["error_rejections"]) or outgoing <= dt:
            continue
        err = float(a["err_est"])
        assert 0 < err <= 1.2 and solver["dt_min"] <= .5*dt < outgoing <= solver["dt_max"]
        total = int(a["niters"])
        calls = int(b["transfers"])+int(b["reuses"])
        possible = []
        for peak in candidates(total, calls, solver["newton_max_iter"]):
            for cauchy in (False, True):
                old, new = growth_caps(peak, cauchy, err)
                # A physical limit, error estimate or prior-step cap can
                # lower the outgoing duration. None can exceed the work cap.
                if dt*old >= outgoing:
                    possible.append((peak, new))
        assert possible, k
        peaks, caps = zip(*possible)
        following = restart[k]
        failures, errors = int(following["newton_rejections"]), int(following["error_rejections"])
        if not failures and not errors:
            assert float(steps[k]["dt"]) == outgoing
        yield dict(step=k, dt=dt, outgoing=outgoing, newton=total, requests=calls,
                   peak_low=min(peaks), peak_high=max(peaks), cap_low=min(caps), cap_high=max(caps),
                   must_cut=int(dt*max(caps) < outgoing), may_cut=int(dt*min(caps) < outgoing),
                   following_newton=failures, following_error=errors)


def measure(series, trace, trial, proposals):
    """Test the decision against a direct replay and count the limiting rows."""
    steps = {r["step"]: r for r in rows(series/"steps.csv")}
    original = {r["step"]: r for r in rows(series/"restart.csv")}
    stages = rows(trace/"stages.csv")
    history = rows(trial/"growth.csv")
    anchor = history[0]["step"]
    recorded = [r for r in stages if r["step"] == anchor and int(r["retained"])]
    assert [r["stage"] for r in recorded] == ["TR", "BDF"]
    peak = max(int(r["newton"]) for r in recorded)
    cauchy = any(int(r["cauchy"]) for r in recorded)
    assert history[0]["cauchy"] == str(cauchy).lower() and int(history[0]["it"]) == peak
    bounds, = [r for r in proposals if r["step"] == int(anchor)]
    assert bounds["peak_low"] <= peak <= bounds["peak_high"]
    first, *following = rows(trial/"steps.csv")
    assert following and first == steps[anchor]
    for h, r in zip(history, [first, *following], strict=True):
        assert h["step"] == r["step"]
        if int(h["nnewton"]):
            pair = (1., .9)
        elif h["radiation_retry"] == "true":
            pair = (1., 1.)
        else:
            pair = growth_caps(int(h["it"]), h["cauchy"] == "true", float(r["err_est"]))
        assert pair == (float(h["original"]), float(h["factor"]))
    assert bounds["cap_low"] <= float(history[0]["factor"]) <= bounds["cap_high"]
    assert float(history[1]["proposal"]) == float(first["dt"])*float(history[0]["factor"])
    assert float(original[anchor]["dt_next"]) == float(first["dt"])*float(history[0]["original"])
    for s in stages:
        folder = trace/s["step"]
        def selected(name):
            return [r for r in rows(folder/name) if int(s["first"]) <= int(r["solve"]) <= int(s["last"])]
        peaks = selected("newton.csv")
        solves = selected("solves.csv")
        linear = selected("linear.csv")
        assert len(peaks) == int(s["newton"]) and sum(int(r["iters"]) for r in linear) == int(s["gmres"])
        assert all(1 <= int(r["row"]) <= 43 for r in peaks)
        stalled = dict.fromkeys(("stalled_trials", "masked_lw6", "free_pass", "largest_lw7",
                                 "largest_min_weight", "descent", "first_merit", "last_merit"), "")
        if s["outcome"] == "material":
            trials = [r for r in selected("trials.csv") if r["solve"] == s["last"]]
            cauchy = [r for r in selected("cauchy.csv") if r["solve"] == s["last"]]
            assert len(trials) == int(s["failed_solve_trials"]) and cauchy
            assert all(float(r["after"]) > float(r["threshold"]) for r in trials)
            assert all(r["strict"] == "true" for r in cauchy)
            stalled.update(
                stalled_trials=len(trials),
                masked_lw6=sum(r["node"] == "6" and r["row"] == "10" and r["at_mask"] == "true"
                               for r in trials),
                free_pass=sum(float(r["unmasked"]) <= float(r["threshold"]) for r in trials),
                largest_lw7=sum(r["raw_node"] == "7" and r["raw_row"] == "10" for r in trials),
                largest_min_weight=min(float(r["raw_weight"]) for r in trials),
                descent=len(cauchy), first_merit=cauchy[0]["before"], last_merit=cauchy[-1]["after"])
        # The largest weighted residual on entry need not be the row
        # preventing convergence. Record the last failed search separately.
        yield dict(step=s["step"], stage=s["stage"], retained=s["retained"], outcome=s["outcome"],
                   solves=len(solves), newton=len(peaks), worst_solve=max(int(r["niters"]) for r in solves),
                   gas=sum(r["row"] == "5" for r in peaks),
                   lw_energy=sum(r["row"] == "10" for r in peaks),
                   lw_flux=sum(r["row"] == "11" for r in peaks),
                   nuclear=sum(24 <= int(r["row"]) <= 42 for r in peaks),
                   turbulence=sum(r["row"] == "43" for r in peaks),
                   gmres=int(s["gmres"]), linear=len(linear), missed=sum(r["met"] != "true" for r in linear),
                   **stalled)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) not in (5, 8):
        raise SystemExit("Enable assertions and supply SERIES CONFIG PRESCRIBED_STEPS OUTPUT [TRACE TRIAL ROWS]")
    series, config, end, out = sys.argv[1:5]
    result = list(screen(Path(series), Path(config), int(end)))
    save(Path(out), result)
    if len(sys.argv) == 8:
        trace, trial, table = map(Path, sys.argv[5:])
        save(table, list(measure(Path(series), trace, trial, result)))
    for key in ("must_cut", "may_cut"):
        group = [r for r in result if r[key]]
        print(key, len(group), "of", len(result), "followed by retries",
              [r["step"]+1 for r in group if r["following_newton"] or r["following_error"]])
    # This is an observable proxy. Even when the sum reaches 31, a
    # discarded shared attempt can keep both retained counts below 16.
    for high in (False, True):
        group = [r for r in result if (r["newton"] >= 31) == high]
        print("total >= 31", high, len(group), "following Newton retries",
              [r["step"]+1 for r in group if r["following_newton"]])
