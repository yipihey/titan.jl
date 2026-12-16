"""Verify the independent continuous scattering experiment at its own clocks."""
from pathlib import Path
import math
import sys
import tomllib

from check_ir_coupled import Emission, clock_after, fields, gas_difference, rows, save, shell_volume, stage
from check_stream_closure import digest
from check_stream_red import BASE, snapshot


def clock(row):
    return float(row["time"]), float(row["time_lo"])


def match(data, ref, bath):
    gas = gas_difference(data, dict(ref, x_chem_2=ref["xH2"]))
    out = {k:gas[k] for k in ("T","rho","xH2","u","w")}
    for k in ("scalar","energy"):
        out[k] = max(abs(x-y)/(bath+y) for x,y in zip(data["2/"+k],ref["2/"+k],strict=True))
    return out


def audit(series, folder, passes, last, destination):
    contract = tomllib.loads((BASE/"contract.toml").read_text())
    parent = BASE/"through200/checkpoint-200"
    root = snapshot(parent,contract)
    scripts = Path(__file__).resolve().parents[1]/"scripts"
    contract["scatter_trial"] = dict(passes=passes, ancestor=digest(parent/"stream.h5"),
        driver=digest(scripts/"stream_scatter_window.jl"),probe=digest(scripts/"stream_scatter_probe.jl"))
    baseline = {clock(r):int(r["step"]) for r in rows(series/"steps.csv")}
    previous = (root.time,root.time_lo)
    assert baseline[previous]==200 and passes>=2 and 200<last<=230
    profile = fields(series/"step-200.h5")
    assert profile["T"]==root.state["T"]
    bath = profile["2/bath"]
    scalar,angular = profile["2/scalar"],profile["2/energy"]
    r = profile["r"]
    v = [shell_volume(a,b) for a,b in zip(r[:-1],r[1:],strict=True)]
    source = Emission(len(v))
    steps = rows(folder/"steps.csv")
    restart = rows(folder/"restart.csv")
    assert len(steps)>=last-200 and len(restart)>=last-200
    intervals,measurements,matched = [],[],[]
    for k in range(201,last+1):
        row, bundle = steps[k-201],restart[k-201]
        assert int(row["step"])==int(bundle["step"])==k
        dt = float(row["dt"])
        assert dt>0 and clock_after(previous,dt)==clock(row)
        assert float(row["balance"])<=root.config["solver"]["h2_coupling_tol"]
        previous = clock(row)
        checkpoint = folder/f"checkpoint-{k}"
        snap = snapshot(checkpoint,contract)
        assert snap.config==root.config and previous==(snap.time,snap.time_lo)
        data = fields(folder/f"step-{k}.h5")
        assert data["r"]==r and all(data[key]==snap.state[key] for key in ("r","T","rho","u","w"))
        assert data["xH2"]==snap.state["x_chem_2"] and data["flux"]==snap.state["F_1"]
        assert data["2/scalar"]==[(e-bath)+lo for e,lo in
            zip(snap.state["E_1"],snap.state["ir_lo"],strict=True)]
        for i in (1,2):
            old,stored = scalar,angular
            scalar,angular,ledger = stage(data,i,row,old,stored,v,bath,source,ray_rows=True)
            scale = [bath+x for x in angular]
            assert min(scale)>0
            delta = [x-y for x,y in zip(scalar,angular,strict=True)]
            inherited = [x-y for x,y in zip(old,stored,strict=True)]
            def peak(a):
                return max(abs(x)/e for x,e in zip(a,scale,strict=True))
            new = [x-y for x,y in zip(delta,inherited,strict=True)]
            intervals.append(dict(**ledger, max_fraction=peak(delta), inherited=peak(inherited),
                                  max_new_fraction=peak(new), centre=delta[0]/scale[0]))
        ref = baseline.get(previous)
        measurements.append(dict(step=k,time=previous[0],low=previous[1],dt=dt,reference=ref,
            centre_T=data["T"][0],centre_rho=data["rho"][0],centre_h2=data["xH2"][0],
            checkpoint=digest(checkpoint/"stream.h5"),angular=bundle["angular"]))
        if ref is not None:
            matched.append(dict(step=k,reference=ref,**match(data,fields(series/f"step-{ref}.h5"),bath)))
    destination.mkdir()
    save(destination/"intervals.csv",intervals)
    save(destination/"accepted.csv",measurements)
    if matched:
        save(destination/"matched.csv",matched)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=6:
        raise SystemExit("Expected SERIES TRIAL PASSES LAST NEW_DIR")
    audit(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),Path(sys.argv[5]))
