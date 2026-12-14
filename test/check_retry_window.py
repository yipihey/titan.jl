"""Audit four continuously evolved Run 57 windows at a common two-part clock."""
import math
from decimal import localcontext
from pathlib import Path
import subprocess
import sys
import tomllib

from check_radiation_trace import GAMMA, rows, save
from cloud_prefix import clock, clock_after, pinned_provenance
from cloud_ray_balance import energy_pairs, history, ray_grid
from compare_cloud_states import compare, read
from refinement_cost import counts, remaining, stamp


def targets(reference, start, end, bins):
    if bins == 0:
        return [stamp(reference[end], "time")]
    goals = []
    for k in range(start+1, end+1):
        t = stamp(reference[k-1], "time")
        for _ in range(bins):
            t = clock_after(t, float(reference[k]["dt_s"])/bins)
            goals.append(t)
        assert t == stamp(reference[k],"time")
    return goals


def acceptance(attempts, dt, limit, active):
    # These windows are chosen to test a single source of rejection.
    # Fail closed on an unaccounted attempt or a different retry path.
    rejected = []
    for attempt in attempts:
        energy = float(attempt["acoustic"])
        fraction = float(attempt["fraction"])
        assert 0 < energy < math.inf and 0 <= fraction < math.inf
        assert float(attempt["erg"])/energy == fraction and float(attempt["limit"]) == limit
        assert attempt["retry"] == str(fraction > limit).lower()
        if active and fraction > limit:
            rejected.append(float(attempt["tr_dt"]))
            continue
        assert float(attempt["tr_dt"]) == GAMMA*dt
        for n, duration in enumerate(reversed(rejected), 1):
            assert duration == math.ldexp(GAMMA*dt,n)
        return len(rejected), fraction
    raise ValueError("No accepted midpoint")


def sequence(run, path, reference, conservation, radiation, start, end, bins, limit):
    def original(k):
        return run/"ck"/f"ck_{k:09d}.h5"

    records = rows(path/"sequence.csv")
    budgets = rows(path/"radiation.csv")
    attempts = rows(path/"attempts.csv")
    trial = iter(attempts)
    goals = targets(reference, start, end, bins)
    base, t, initial = read(original(start), precise=True)
    counters = counts(original(start))
    assert t == stamp(reference[start], "time")
    goal = 0
    passing = []
    for i, (s, r) in enumerate(zip(records, budgets, strict=True), start+1):
        checkpoint = path/f"trial-{i}.h5"
        cfg, stop, state = read(checkpoint, precise=True)
        dt = float(s["dt_s"])
        assert cfg == base and state["r"] == initial["r"] and state["r"][0] == 0
        assert min(state["rho"]) > 0 and min(state["T"]) > 0 and min(state["E"]) >= 0
        assert (state["T"][0], state["rho"][0], state["x_chem_2"][0]) == (
            float(s["centre_K"]), float(s["centre_rho"]), float(s["centre_xH2"]))
        assert i == int(s["step"]) == int(r["step"]) and 0 < dt == float(r["dt_s"])
        assert clock(checkpoint, precise=True) == (i, stop[0], dt, stop[1])
        assert stop == stamp(s, "time") == clock_after(t, dt)
        assert int(s["goal"]) == goal+1 and t < stop <= goals[goal]
        rejected, fraction = acceptance(trial, dt, limit, bins == 0)
        passing.append(fraction)
        assert rejected == int(s["rejected_newton"]) and int(s["rejected_error"]) == 0
        counters = (counters[0]+1, counters[1]+rejected, counters[2])
        assert counts(checkpoint) == counters
        assert float(s["dE_tot"])+float(s["flux_work"])-float(s["src_net"]) == float(s["imbalance"])
        assert float(r["absolute_erg"]) >= abs(float(r["signed_erg"]))
        if bins == 0:
            assert float(s["cap_s"]) == remaining(t, goals[0])
            assert math.ldexp(dt,rejected) == min(float(s["proposal_s"]),float(s["cap_s"]))
        if bins == 1:
            assert r == radiation[i]
            assert all(s[key] == conservation[i][key] for key in ("dE_tot","flux_work","src_net","imbalance"))
            assert all(s[key] == conservation[i]["h2_"+key] for key in ("escaped_erg","held_erg"))
            subprocess.run(["h5diff", "-q", original(i), checkpoint], check=True)
        if stop == goals[goal]:
            goal += 1
        t = stop
    assert goal == len(goals) and t == stamp(reference[end], "time")
    assert next(trial, None) is None
    def total(table, key):
        return math.fsum(float(s[key]) for s in table)

    summary = dict(bins=bins, steps=len(records), elapsed_s=remaining(stamp(reference[start],"time"),t),
                   triggers=sum(r["retry"]=="true" for r in attempts), max_accepted_fraction=max(passing),
                   gmres=int(total(records,"gmres")), transfers=int(total(records,"transfers")),
                   absolute_erg=total(budgets,"absolute_erg"), signed_erg=total(budgets,"signed_erg"),
                   imbalance_erg=total(records,"imbalance"),
                   gross_imbalance_erg=math.fsum(abs(float(r["imbalance"])) for r in records),
                   escaped_erg=total(records,"escaped_erg"), held_erg=total(records,"held_erg"),
                   centre_K=state["T"][0], centre_rho=state["rho"][0], centre_xH2=state["x_chem_2"][0],
                   shell14_K=state["T"][13], face14_cm_s=state["u"][14], shell14_E5=state["E_5"][13])
    return summary, checkpoint


def performance(path, summary):
    costs = rows(path/"cost.csv")
    seq = rows(path/"sequence.csv")
    assert len(seq) == len(costs) == summary["steps"] > 1
    assert all(a["step"]==b["step"] for a,b in zip(costs,seq,strict=True))
    seconds = math.fsum(float(r["wall_s"]) for r in costs[1:])
    advanced = math.fsum(float(r["dt_s"]) for r in seq[1:])
    return dict(bins=summary["bins"], first_wall_s=costs[0]["wall_s"],
                first_compile_s=costs[0]["compile_s"], subsequent_wall_s=seconds,
                subsequent_simulated_s=advanced, subsequent_rate=advanced/seconds,
                subsequent_mean_bytes=math.fsum(int(r["bytes"]) for r in costs[1:])/(len(costs)-1),
                peak_rss_bytes=max(int(r["peak_rss_bytes"]) for r in costs))


def flux_history(run, folder, start, reports, face):
    """Follow the internal face with the largest trial IR flux difference."""
    base, radii, bath, shells = ray_grid(run/"ck"/"ck_000000000.h5")
    j = face-1  # one-based index includes the origin
    assert 0 < j < len(shells)

    def sample(path, bins, step):
        cfg, t, state = read(path, precise=True)
        assert cfg == base and state["r"] == radii
        low, pairs = energy_pairs(bath, shells, history(path,len(shells)), state["E_1"], state["ir_lo"])
        row = dict(bins=bins, step=step, time_s=t[0], time_lo_s=t[1],
                   dt_s=clock(path, precise=True)[2], face=face, radius_cm=radii[j],
                   flux=state["F_1"][j], min_I_B=float(low/bath))
        for side, (s, a) in zip(("inner","outer"), pairs[j-1:j+1], strict=True):
            row[side+"_scalar"] = float(s)
            row[side+"_angular"] = float(a)
            row[side+"_gap"] = float((s-a)/s)
        return row

    yield sample(run/"ck"/f"ck_{start:09d}.h5", "start", start)
    for report in reports:
        n = report["bins"]
        for i in range(start+1, start+1+report["steps"]):
            yield sample(folder/f"b{n}"/f"trial-{i}.h5", n, i)


def main(run, prefix, folder, out, start, end):
    if not __debug__:
        raise RuntimeError("Enable checks")
    pinned_provenance(run,prefix/"prefix.sha256",[0,*range(start,end+1)])
    limit = tomllib.loads((run/"config.toml").read_text())["solver"]["dterr_rtol"]
    ref = [{int(row["step"]):row for row in rows(prefix/name)}
           for name in ("solver.csv","conservation.csv","radiation_budget.csv")]
    reports, endpoints, errors = [], {}, []
    for n in (1,0,2,4):
        report, endpoints[n] = sequence(run,folder/f"b{n}",*ref,start,end,n,limit)
        reports.append(report)
    for a,b in ((4,1),(4,0),(4,2),(2,1)):
        for d in compare(endpoints[a], endpoints[b]):
            if d["field"] in ("T","rho","u","w","m","E","F","x_chem","h2_pops") or d["field"].startswith(("E_","F_")):
                errors.append(dict(base=a, trial=b, **d))
    peak, = (r for r in errors if (r["base"],r["trial"],r["field"]) == (4,0,"F_1"))
    with localcontext() as ctx:
        ctx.prec = 80  # same cylinder subtraction as cloud_ray_balance
        flux = list(flux_history(run,folder,start,reports,peak["max_abs_index"]))
    assert flux[-1]["flux"] == peak["reference_at_change"]
    out.mkdir()
    save(out/"flux.csv",flux)
    save(out/"summary.csv",reports)
    save(out/"fields.csv",errors)
    save(out/"cost.csv",[performance(folder/f"b{r['bins']}",r) for r in reports])


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:5]),*map(int,sys.argv[5:]))
