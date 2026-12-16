"""Account for the retained gas, H2 refresh and six continuum rows in Run 66."""
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess
import sys

from check_ir_coupled import fields
from check_radiation_trace import B, C2, GAMMA, NG, budget, rows, save
from check_stream_lw_stage import native


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read_power(path):
    names = [part+"/"+name for part in ("tr","bdf")
             for name in ("combined","temperature","continuum")]
    args = [arg for name in names for arg in ("-d",name)]
    raw = subprocess.check_output(["h5dump","-m","%.17g","-y",*args,path], text=True)
    result = {}
    for key, block in zip(names,re.findall(r"DATA \{\n(.*?)\n\s*\}",raw,re.S),strict=True):
        values = list(map(float,block.split(",")))
        assert all(map(math.isfinite,values))
        result[key] = values
    return result


def separate(combined, temperature, continuum):
    assert len(continuum) == NG*len(temperature)
    gas = []
    for k,(flag,t) in enumerate(zip(combined,temperature,strict=True)):
        assert flag in (0,1)
        # In LTE the temperature row already includes every radiation row.
        gas.append(math.fsum([t]+[-x for x in continuum[k*NG:(k+1)*NG]]) if flag else t)
    return gas


def shell_rows(profile, state, k, i, h, mask, gas, continuum):
    """Use a common final thermal scale per H nucleus for both stages."""
    from check_line_depths import K, M_H, shell_volume
    for j, power in enumerate(gas):
        volume = shell_volume(*state["r"][j:j+2])
        hydrogen = state["Y_nuc_1"][j]+2*state["Y_nuc_2"][j]
        scale = volume*state["rho"][j]*hydrogen/M_H*K*state["T"][j]
        energy = volume*(profile[f"{i}/bath"]+profile[f"{i}/energy"][j])
        assert min(scale,energy)>0
        bands = continuum[NG*j:NG*(j+1)]
        ir = h*bands[0]
        combined = h*math.fsum([power,*bands])
        yield dict(step=k,stage=i,zone=j+1,combined=int(mask[j]),scale_erg=scale,
                   gas_erg=h*power,ir_erg=ir,total_erg=combined,ir_over_local_ir=ir/energy,
                   ir_over_scale=ir/scale,gas_over_scale=h*power/scale,total_over_scale=combined/scale)


def audit_step(series, replay, step, line, band, control, powers=None, *, mixed=False, local=None):
    k = int(step["step"])
    assert all(line[key] == step[key] for key in ("step","time","time_lo","dt","escaped_erg"))
    assert step["step"] == band["step"] and step["dt"] == band["dt_s"]
    assert digest(replay/f"rows-{k}.h5") == line["rows"]
    data = read_power(replay/f"rows-{k}.h5")
    profile = fields(series/f"step-{k}.h5",mixed=mixed)
    _, clock, state = native(series,k)
    assert clock == (float(step["time"]),float(step["time_lo"]))
    assert profile["r"] == state["r"] and profile["T"] == state["T"]
    n = len(state["T"])
    dt = float(step["dt"])
    shift, stages, gas_terms = [], [], []
    result = dict(step=k)
    if control:
        directory = control/str(k)/"control"
        assert rows(directory/"steps.csv") == [step]
        accepted = rows(directory/"stages.csv")[-2:]
        raw = rows(directory/"gas.csv")
    for i,(part,h) in enumerate((("tr",dt*GAMMA*(1+B)),("bdf",dt*C2)),1):
        c = data[part+"/continuum"]
        mask = data[part+"/combined"]
        gas = separate(mask,data[part+"/temperature"],c)
        if powers is not None:
            powers[part] = gas
        assert len(gas) == n and c[::NG] == profile[f"{i}/residual"]
        if local is not None:
            local.extend(shell_rows(profile,state,k,i,h,mask,gas,c))
        if control:
            stage = accepted[i-1]
            assert float(stage["theta"]) == (.5 if i == 1 else 1.)
            assert gas == [float(r["row"]) for r in raw if r["solve"] == stage["solve"]]
        stages.append(([dict(power=x) for x in c],h,None,state))
        length = profile[f"{i}/h"]
        key = "transport" if mixed else "power_c"
        shift.append(length*profile[f"{i}/{key}"][-1]-length*profile[f"{i}/lab"][-1])
        gas_terms.extend(h*x for x in gas)
        result[part+"_combined"] = int(sum(mask))
        result[part+"_gas_erg"] = h*math.fsum(gas)
    for key,x in budget(stages,"power").items():
        assert float(band[key]) == x, (k,key,band[key],x)
    for kind,field in (("held","held_erg"),("escape","escaped_erg")):
        integral = dt*(GAMMA*(1+B)*float(line["tr_"+kind])+C2*float(line["bdf_"+kind]))
        assert integral == float(line[field])
    adjusted = math.fsum([float(step["imbalance"]),*shift])
    escaped = float(line["escaped_erg"])
    refresh = escaped-float(line["held_erg"])
    rad = float(band["signed_erg"])
    remaining = math.fsum([adjusted,-refresh,-rad,-math.fsum(gas_terms)])
    return dict(**result,adjusted_erg=adjusted,gas_erg=math.fsum(gas_terms),
                refresh_erg=refresh,continuum_erg=rad,remaining_erg=remaining,
                escaped_erg=escaped,remaining_over_escape=remaining/escaped if escaped else None)


def audit(series, replay, out, control=None, *, export=None, archive=False, mixed=False, shells=None):
    if not __debug__:
        raise RuntimeError("Energy verification requires Python assertions")
    reference = {r["step"]:r for r in rows(series/"steps.csv")}
    angular = {r["step"]:r["angular"] for r in rows(series/"restart.csv")}
    name = "mixed_energy_observer.jl" if mixed else "stream_energy_observer.jl"
    observer = digest(Path(__file__).resolve().parents[1]/"scripts"/name)
    # Archive mode reads the original observer output alongside the
    # compact profile series. It makes no claim of a second solver run.
    steps = rows(replay.parent/"leg/steps.csv" if archive else replay/"steps.csv")
    start = int(steps[0]["step"])
    result, records = [], []
    local = [] if shells is not None else None
    for i,(step,line,band) in enumerate(zip(steps,rows(replay/"line_work.csv"),
                                            rows(replay/"radiation_budget.csv"),strict=True)):
        key = step["step"]
        assert int(key) == start+i and step == reference[key]
        assert line["angular"] == angular[key] and line["energy_observer"] == observer
        if not archive:
            subprocess.run(["h5diff","-q",series/f"step-{key}.h5",replay/f"step-{key}.h5"], check=True)
        powers = {}
        result.append(audit_step(series,replay,step,line,band,control,powers,mixed=mixed,local=local))
        if export:
            # Bind the audited powers to the reference bundle. A cold replay
            # can have different HDF5 container bytes at identical state.
            checkpoint = (series/f"checkpoint-{key}"/"sha256").read_text().strip()
            records.append(dict(step=step,checkpoint=checkpoint,line=line,band=band,
                                closure=result[-1],power=powers))
    save(out,result)
    if shells is not None:
        save(shells,local)
    if export:
        with export.open("x") as f:
            json.dump(records,f,allow_nan=False,separators=(",",":"))


if __name__ == "__main__":
    import argparse
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("series","replay","out"):
        cli.add_argument(name,type=Path)
    cli.add_argument("control",type=Path,nargs="?")
    cli.add_argument("--mixed",action="store_true",help="Use the mixed driver and the actual outer face power")
    cli.add_argument("--shells",type=Path,help="Also write stage residuals in erg and per final H nucleus kT")
    cli.add_argument("--export",type=Path,help="Write verified stage powers for pack_stream_frames.py")
    audit(**vars(cli.parse_args()))
