"""Compare LW leverage on chemistry, Newton stopping and timestep decisions."""
import math
from pathlib import Path
import sys
from types import SimpleNamespace

from check_lw_dose import measure, rates
from check_mixed_lw import response
from check_native_cloud_lw import attempts, stopping_counts
from cloud_prefix import clock_after
from cloud_retry_cost import GAMMA, C2
from compare_cloud_states import checkpoint_config, read
from compare_projection_window import records, save
from lw_budget import band
from refinement_cost import stamp


def endpoint_sensitivity(new, dt):
    """Perturb only the endpoint LW energy by its full value at fixed gas state."""
    s = new.state
    c = response(new,extrapolate=True)
    exposure = [dt*r for r in rates(new,c)]
    absolute = [x*v for x,v in zip(s["x_chem_2"],exposure,strict=True)]
    groups = range(1,2+len(new.config["radiation"]["edges_ev"]))
    share = [v/math.fsum(s[f"E_{g}"][i] for g in groups) for i,v in enumerate(s["E_3"])]
    j,k,z = (max(range(len(v)),key=v.__getitem__) for v in (exposure,absolute,share))
    assert 0<=absolute[k]<=exposure[j]<math.inf and 0<=share[z]<=1
    return dict(exposure=exposure[j],zone=j+1,T_K=s["T"][j],absolute_xH2=absolute[k],
                absolute_zone=k+1,absolute_K=s["T"][k],max_share=share[z],share_zone=z+1,
                share_K=s["T"][z],fit_absolute=max(v for v,t in zip(absolute,s["T"],strict=True)
                                                  if 10<=t<=1e4))


def screen(root, n, dt, row, probes, tol, *, details=None):
    def snapshot(i):
        cfg, time, data = read(root/"ck"/f"ck_{i:09d}.h5", precise=True)
        return SimpleNamespace(config=checkpoint_config(cfg), time=time, state=data)

    old, new = snapshot(n-1), snapshot(n)
    assert old.config == new.config and old.state["r"] == new.state["r"]
    assert new.time == stamp(row,"time") == clock_after(old.time,dt)
    group, factor = band(new.config["radiation"]["edges_ev"])
    assert group == 3 and dt > 0
    free = dt * factor * max(max(s.state["E_3"]) for s in (old,new))
    direct = measure(n,dt,old,new)
    if details is not None:
        sensitivity = endpoint_sensitivity(new,dt)
        assert sensitivity["exposure"]==direct["end"]
        details.append(dict(label=root.name,step=n,dt_s=dt,**sensitivity))
    assert free >= direct["peak"] >= direct["in_range"] >= 0
    assert tol == new.config["solver"]["newton_tol"]
    relative = max(dt*c*abs(e*(1+tol)-e) for e,c in
                   zip(new.state["E_3"],response(new,extrapolate=True),strict=True))
    assert len(probes)==2
    for mode, target in (("relative",relative),("held",direct["held"])):
        probe, = (r for r in probes if r["mode"]==mode)
        assert float(probe["dt"])==dt
        # Independent column sum, shielding function and rate conversion.
        assert math.isclose(float(probe["exposure"]),target,rel_tol=32*sys.float_info.epsilon)
        assert all(0<=float(probe[k])<math.inf for k in ("thermal","momentum","max_discrepancy"))
    return dict(unshielded=free, shielded=direct["peak"], outside_fit=direct["hot"],
                in_range=direct["in_range"], held=direct["held"])


def audit(inputs, trace, *, details=None):
    errors, updates, probes = (list(records(trace/f"{name}.csv")) for name in ("errors","updates","hold"))
    for case in records(trace/"summary.csv"):
        label, n = case["label"], int(case["step"])
        root = inputs/label
        row, = (r for r in records(root/"solver.csv") if int(r["step"]) == n)
        dt, tol = float(case["dt"]), float(case["tol"])
        assert dt == float(row["dt_s"]) and int(case["gmres"]) == int(row["gmres"])
        assert float(case["emax"]) == float(row["error_estimate"])

        def select(rows):
            return [r for r in rows if r["label"] == label and int(r["step"]) == n]

        terms, changes = select(errors), select(updates)
        assert len(changes) == int(case["updates"])
        assert max(float(r["value"]) for r in terms if r["family"]=="E3") == float(case["lw_peak"])
        # Failed stages never reach the timestep estimator. Keep them
        # separate, while including their corrections in the stopping audit.
        completed = {float(r["dt"]) for r in terms}
        stages = {(theta, h*scale) for h in completed for theta, scale in ((0.5,GAMMA),(1.,C2))}
        full = [r for r in changes if (float(r["theta"]),float(r["dt"])) in stages]
        incomplete = len(changes)-len(full)
        assert not incomplete or int(row["rejected_newton"]) > 0
        for result in attempts(row,terms,full,tol):
            peak, = (r for r in terms if float(r["dt"])==result["dt_s"] and r["family"]==result["winner"])
            yield dict(label=label, shell=int(peak["k"]), **result)

        yield dict(label=label, step=n, dt_s=dt, gmres=int(row["gmres"]), updates=len(changes),
                   incomplete=incomplete, **stopping_counts(changes,tol),
                   **screen(root,n,dt,row,select(probes),tol,details=details))


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    args = sys.argv[1:]
    details = [] if args[:1]==["--sensitivity"] else None
    inputs, out, *traces = map(Path,args[1:] if details is not None else args)
    results = [r for trace in traces for r in audit(inputs,trace,details=details)]
    out.mkdir()
    if details is not None:
        save(out/"sensitivity.csv",details)
    save(out/"estimates.csv", (r for r in results if "winner" in r))
    save(out/"steps.csv", (r for r in results if "gmres" in r))
